-- |
-- Module      : Geometry.Algorithms.Contour.DualContouring
-- Description : 3D iso-surface extraction by the dual contouring algorithm
--
-- = Dual contouring
--
-- This module implements the /dual contouring/ algorithm
-- [Ju, Losasso, Schaefer, Warren 2002] for extracting a polygonal mesh
-- approximating an iso-surface \( \{ x \in \mathbb{R}^3 \mid f(x) = c \} \)
-- of a scalar field \( f : \mathbb{R}^3 \to \mathbb{R} \) sampled on a
-- regular 'Grid3'.
--
-- Unlike 'Geometry.Algorithms.Contour.MarchingCubes.isoSurfaces', which
-- places one vertex per crossed edge and stitches them into triangles
-- using a fixed lookup table, dual contouring places /one vertex per
-- cell/ (the minimiser of the squared distance to the tangent planes
-- defined by the field gradient at the edge crossings) and emits one
-- quad per crossed /edge/ of the grid, connecting the minimiser vertices
-- of the (up to four) cubes that share that edge. The resulting quad
-- mesh closely approximates sharp features whenever the field gradient
-- is supplied.
--
-- The pipeline is:
--
-- 1. Sample @f@ on every node of the grid with 'valueTable3' (reused
--    from "Geometry.LookupTable.Lookup3").
-- 2. Threshold the samples against the contour value with
--    'Geometry.Algorithms.Contour.MarchingCubes.applyThreshold3',
--    yielding an 'XO3' label per node.
-- 3. 'classifyCubes' packs the eight corner labels of every cube into a
--    'CubeClassification'.
-- 4. For every cube that the surface crosses, 'cellMinimiser' computes
--    the optimal vertex by solving the least-squares system
--    \( \sum_i (\nabla f_i \cdot x - \nabla f_i \cdot p_i) = 0 \) over
--    the crossed edges, where \( p_i \) is the crossing point and
--    \( \nabla f_i \) the field gradient there. A centroid fall-back is
--    used when the normal matrix is degenerate. The per-cube minimisers
--    are precomputed in parallel and stored in a 3D vector.
-- 5. 'cubesToQuads' iterates over every /edge/ of the grid. Whenever the
--    surface crosses the edge (the two endpoint labels differ), the up
--    to four cubes sharing that edge contribute their minimiser vertices
--    to a single 'Quad3'. Boundary edges (with fewer than four sharing
--    cubes) are skipped. The quad's winding is chosen so that its
--    'quadNormal' points from the inside of the surface outward.
-- 6. 'groupConnectedComponents' partitions the per-slice quad lists
--    into globally connected components by splitting each quad into two
--    'Triangle3's and feeding the triangle soup through the same
--    per-slice union-find + boundary-merge machinery used by marching
--    cubes (see "Geometry.Algorithms.Contour.MarchingCubes"). The
--    components are then repacked into quads.
--
-- The top-level entry point 'dualContour' wires these stages together.
-- 'writeQuadSTL' serialises the result as an ASCII STL file (each quad
-- is emitted as two triangles), grouped by connected component.
--
-- == Partial application / caching
--
-- Like 'isoSurfaces', 'dualContour' caches the sampling of the field by
-- partially applying the grid and the field. Reuse the partial
-- application across several thresholds:
--
-- @
-- grid :: 'Grid3'
-- grid = 'Geometry.LookupTable.Lookup3.Grid3' ('Vec3' (-3) (-3) (-3), 'Vec3' 3 3 3) (60, 60, 60)
--
-- -- Good: sample f once, then probe many iso values.
-- surfaces :: 'Double' -> [['Quad3']]
-- surfaces = 'dualContour' grid f gradient
-- @
--
-- == Gradients
--
-- 'dualContour' takes an explicit gradient function @Vec3 -> Vec3@ in
-- addition to the scalar field. If you do not know the analytic gradient
-- of your field, use 'numericGradient3' to build a central-difference
-- approximation from the scalar field itself.
--
-- == Parallelism
--
-- Thresholding, classification, minimiser computation and quad
-- generation are parallelised per slice with 'parTraversable', mirroring
-- the marching-cubes module.
module Geometry.Algorithms.Contour.DualContouring where



import           Control.DeepSeq
import           Control.Parallel.Strategies
import           Data.Bits                   (testBit)
import           Data.Foldable
import           Data.Vector                 (Vector, (!))
import qualified Data.Vector                 as V
import qualified Data.Vector.Unboxed         as VU
import           System.IO

import Geometry.Core
import Geometry.LookupTable.Lookup3

import Geometry.Algorithms.Contour.MarchingCubes


-- * Entry point

-- | Find iso-surfaces of a function in three dimensions, the surfaces
-- \( \{ x \mid f(x) = \text{threshold} \} \), using dual contouring.
--
-- 'dualContour' caches the sampling of the field by partially applying
-- the grid and the field. Reuse the partial application across several
-- thresholds:
--
-- @
-- grid :: 'Grid3'
-- grid = 'Geometry.LookupTable.Lookup3.Grid3' ('Vec3' (-3) (-3) (-3), 'Vec3' 3 3 3) (60, 60, 60)
--
-- -- Good: sample f once, then probe many iso values.
-- surfaces :: 'Double' -> [['Quad3']]
-- surfaces = 'dualContour' grid f gradient
-- @
--
-- The @gradient@ argument supplies the field gradient \( \nabla f \) at
-- the edge crossing points; it is used to position each cell's vertex at
-- the minimiser of the squared distance to the tangent planes. Use
-- 'numericGradient3' if you do not have an analytic gradient.
dualContour
    :: Grid3
    -> (Vec3 -> Double) -- ^ Scalar field
    -> (Vec3 -> Vec3)   -- ^ Gradient of the scalar field
    -> Double           -- ^ Iso-surface threshold
    -> [[Triangle3]]        -- ^ Quad mesh of the iso-surface, grouped by connected components
dualContour grid f gradient =
    let table = valueTable3 grid f
    in \threshold ->
        let tableThresholded = applyThreshold3 threshold table
            classified = classifyCubes tableThresholded
            tolerance = 1e-3
            minimisers = computeMinimisers grid f gradient threshold tolerance classified
            quadSlices = cubesToQuads grid tableThresholded minimisers
            triComponents = groupConnectedComponents
                              (map (concatMap quadToTriangle3) quadSlices)
        in triComponents


-- | Serialise a list of connected components (as produced by
--   'dualContour') to an ASCII STL file. Each 'Quad3' is emitted as two
--   triangles. The file is structured as a top-level @solid model@
--   containing one nested @solid component_N@ per component, matching
--   'writeSTL'.
writeQuadSTL
    :: FilePath
    -> [[Quad3]] -- ^ List of quads grouped by connected components
    -> IO ()
writeQuadSTL filePath components = do
    h <- openFile filePath WriteMode
    hPutStrLn h "solid model"
    for_ (zip [0..] components) $ \(i, quads) -> do
        hPutStrLn h $ "  solid component_" ++ show i
        for_ quads $ \quad -> do
            let Triangle3 n1 vs1 = quadTriangle1 quad
                Triangle3 n2 vs2 = quadTriangle2 quad
            writeFacet h n1 vs1
            writeFacet h n2 vs2
        hPutStrLn h $ "  endsolid component_" ++ show i
    hPutStrLn h "endsolid model"
  where
    writeFacet h (Vec3 nx ny nz) (v0, v1, v2) = do
        hPutStrLn h $ "  facet normal " ++ show nx ++ " " ++ show ny ++ " " ++ show nz
        hPutStrLn h "    outer loop"
        hPutStrLn h $ "      vertex " ++ showVec v0
        hPutStrLn h $ "      vertex " ++ showVec v1
        hPutStrLn h $ "      vertex " ++ showVec v2
        hPutStrLn h "    endloop"
        hPutStrLn h "  endfacet"
    showVec (Vec3 x y z) = show x ++ " " ++ show y ++ " " ++ show z



-- * Quads

-- | A planar quadrilateral in 3D, defined by four vertices in winding
--   order. Dual contouring emits one 'Quad3' per crossed edge of the
--   grid, connecting the minimiser vertices of the (up to four) cubes
--   that share the edge.
data Quad3 = Quad3 !Vec3 !Vec3 !Vec3 !Vec3
    deriving (Eq, Ord, Show)

instance NFData Quad3 where
    rnf (Quad3 a b c d) = rnf a `seq` rnf b `seq` rnf c `seq` rnf d

-- | The four vertices of a 'Quad3', in order.
quadVertices :: Quad3 -> (Vec3, Vec3, Vec3, Vec3)
quadVertices (Quad3 a b c d) = (a, b, c, d)

-- | Outward unit normal of a 'Quad3', computed from the first three
--   vertices via 'computeNormal'. Returns the fallback normal @(0,0,1)@
--   for degenerate (zero-area) quads so the downstream STL export
--   always has a valid normal vector.
quadNormal :: Quad3 -> Vec3
quadNormal (Quad3 a b c _) = computeNormal a b c

-- | Split a 'Quad3' into its two constituent 'Triangle3's. The
--   diagonal runs from the first to the third vertex. Both triangles
--   inherit the quad's normal (so the two halves stay coplanar and
--   preserve a consistent orientation for STL export).
quadToTriangle3 :: Quad3 -> [Triangle3]
quadToTriangle3 q@(Quad3 a b c d) =
    let n = quadNormal q
    in [ Triangle3 n (a, b, c)
       , Triangle3 n (a, c, d)
       ]

-- | The two 'Triangle3's of a 'Quad3' as a pair, for 'writeQuadSTL'.
quadTriangle1, quadTriangle2 :: Quad3 -> Triangle3
quadTriangle1 q@(Quad3 a b c _) = Triangle3 (quadNormal q) (a, b, c)
quadTriangle2 q@(Quad3 a _ c d) = Triangle3 (quadNormal q) (a, c, d)


-- * Step 5: Cell minimisers

-- $minimiser
--
-- For each cube the surface crosses, we place a single vertex that
-- minimises the sum of squared distances to the tangent planes of the
-- surface at the edge crossing points. Each crossed edge @e@
-- contributes the constraint
--
-- \[ \nabla f(p_e) \cdot (x - p_e) = 0 \]
--
-- where @p_e@ is the crossing point on the edge and @\nabla f(p_e)@ the
-- field gradient there (the surface normal). Stacking all constraints
-- yields the normal equations
--
-- \[ \left( \sum_e n_e n_e^{\top} \right) x = \sum_e (n_e n_e^{\top}) p_e \]
--
-- a symmetric positive-definite 3×3 system solved directly with Cramer's
-- rule. When the system is degenerate (the crossed edges are all
-- parallel, so the normal matrix is rank-deficient) we fall back to the
-- centroid of the crossing points.

-- | Compute the minimiser vertex of a single cell, given the crossing
--   points and gradients on every crossed edge. The two lists are
--   parallel and contain one entry per crossed edge (both empty when
--   the surface does not cross the cell, in which case the zero vector
--   is returned). The result is clamped to the cube's bounding box so
--   the minimiser can never escape the cell, even when the normal
--   matrix is ill-conditioned.
cellMinimiser
    :: (Vec3, Vec3) -- ^ Cube bounding box (min, max)
    -> [Vec3]   -- ^ Crossing points @p_e@ on the crossed edges
    -> [Vec3]   -- ^ Field gradients @\nabla f(p_e)@ at the crossing points
    -> Vec3     -- ^ The minimiser vertex (clamped to cube, or centroid on degeneracy)
cellMinimiser bounds points gradients
    | null points = zero
    | otherwise   =
        let (a, b) = foldl' addTerm (zeroMatrix, zero) (zip gradients points)
            cent   = centroid points
            sol   = solveLinear3 a b cent
            clamped = clampVec3 bounds sol
        in if isNaNVec3 clamped then cent else clamped
  where
    addTerm (m, r) (n, p) =
        let Vec3 nx ny nz = n
            Vec3 px py pz = p
            -- outer product n n^T
            m' = addMatrix m
                ( Vec3 (nx*nx) (nx*ny) (nx*nz)
                , Vec3 (ny*nx) (ny*ny) (ny*nz)
                , Vec3 (nz*nx) (nz*ny) (nz*nz)
                )
            -- (n n^T) p = n (n . p)
            dp = nx*px + ny*py + nz*pz
            r' = r +. (dp *. n)
        in (m', r')

-- | Centroid (arithmetic mean) of a non-empty list of points.
centroid :: [Vec3] -> Vec3
centroid [] = zero
centroid xs  = vsum xs /. fromIntegral (length xs)

-- | Increment all three components of an 'IVec3' by 1 (gives the
--   diagonally opposite corner of a cube).
incIVec3 :: IVec3 -> IVec3
incIVec3 (IVec3 i j k) = IVec3 (i+1) (j+1) (k+1)

-- | A 3x3 matrix stored as three rows of three doubles.
type Matrix3 = (Vec3, Vec3, Vec3)

zeroMatrix :: Matrix3
zeroMatrix = (zero, zero, zero)

addMatrix :: Matrix3 -> Matrix3 -> Matrix3
addMatrix (a1, b1, c1) (a2, b2, c2) = (a1 +. a2, b1 +. b2, c1 +. c2)

-- | Clamp each component of a 'Vec3' to the given (min, max) bounds.
clampVec3 :: (Vec3, Vec3) -> Vec3 -> Vec3
clampVec3 (Vec3 lox loy loz, Vec3 hix hiy hiz) (Vec3 x y z) =
    Vec3 (clamp lox hix x) (clamp loy hiy y) (clamp loz hiz z)
  where
    clamp lo hi v = max lo (min hi v)

-- | Check whether any component is @NaN@.
isNaNVec3 :: Vec3 -> Bool
isNaNVec3 (Vec3 x y z) = isNaN x || isNaN y || isNaN z

-- | Solve the 3x3 linear system @A x = b@ by Cramer's rule. Returns
--   the @fallback@ when @A@ is (near) singular — the singularity test
--   is /relative/ to the matrix's Frobenius norm so that even
--   moderately ill-conditioned matrices (not just exactly singular
--   ones) fall back to the centroid rather than producing extrapolated
--   vertices far outside the cell.
solveLinear3 :: Matrix3 -> Vec3 -> Vec3 -> Vec3
solveLinear3 m@(Vec3 a00 a01 a02
              ,Vec3 a10 a11 a12
              ,Vec3 a20 a21 a22) (Vec3 b0 b1 b2) fallback =
    let detA = a00 * (a11*a22 - a12*a21)
             - a01 * (a10*a22 - a12*a20)
             + a02 * (a10*a21 - a11*a20)
        frob = frobeniusNorm m
        -- Relative threshold: the matrix is singular if |det| is tiny
        -- compared to ||A||^3.  The 1e-10 factor is conservative.
        threshold = 1e-10 * frob * frob * frob
    in if abs detA <= max 1e-12 threshold
        then fallback
        else
            let inv = 1 / detA
                x = ( (b0  * (a11*a22 - a12*a21)
                      - a01 * (b1 *a22 - a12*b2 )
                      + a02 * (b1 *a21 - a11*b2 )) * inv )
                y = ( (a00 * (b1 *a22 - a12*b2 )
                      - b0  * (a10*a22 - a12*a20)
                      + a02 * (a10*b2  - b1 *a20)) * inv )
                z = ( (a00 * (a11*b2  - b1 *a21)
                      - a01 * (a10*b2  - b1 *a20)
                      + b0  * (a10*a21 - a11*a20)) * inv )
            in Vec3 x y z

frobeniusNorm :: Matrix3 -> Double
frobeniusNorm (Vec3 a00 a01 a02, Vec3 a10 a11 a12, Vec3 a20 a21 a22) =
    sqrt (a00*a00 + a01*a01 + a02*a02
        + a10*a10 + a11*a11 + a12*a12
        + a20*a20 + a21*a21 + a22*a22)


-- | Precompute the minimiser vertex of every cube of the grid. Cubes
--   that the surface does not cross (cube index 0 or 255) get the zero
--   vector as a placeholder; they are never referenced by 'cubesToQuads'
--   because a crossed grid edge always lies inside cubes that cross the
--   surface. The outer (@i@) axis is evaluated in parallel with
--   'parTraversable'.
computeMinimisers
    :: Grid3
    -> (Vec3 -> Double)
    -> (Vec3 -> Vec3)
    -> Double
    -> Double
    -> Vector (Vector (Vector CubeClassification))
    -> Vector (Vector (Vector Vec3))
computeMinimisers grid f gradient threshold tolerance classified =
    withStrategy (parTraversable rdeepseq) $
        V.imap (\i jSlice -> V.imap (\j kSlice -> V.imap (\k classification ->
            cellMinimiserFor (IVec3 i j k) classification) kSlice) jSlice) classified
  where
    cellMinimiserFor origin classification =
        let idx = cubeIndex classification
        in if idx == 0 || idx == 255
            then zero
            else
                let edges    = cubeEdges origin
                    edgeBits = edgeTable VU.! idx
                    crossings =
                        [ edgeInterpolation grid f threshold edge tolerance
                        | (ei, edge) <- zip [0 .. 11] (V.toList edges)
                        , testBit edgeBits ei
                        ]
                    grads = map gradient crossings
                    cubeMin = fromGrid3 grid origin
                    cubeMax = fromGrid3 grid (incIVec3 origin)
                    bounds  = (cubeMin, cubeMax)
                in cellMinimiser bounds crossings grads


-- * Step 6: Generate quads from crossed edges

-- $quads
--
-- We iterate over every edge of the grid. A grid edge is crossed by the
-- surface iff its two endpoint nodes carry different 'XO3' labels. Each
-- crossed edge is shared by up to four cubes; their precomputed
-- minimiser vertices form a single 'Quad3'. Boundary edges (with fewer
-- than four sharing cubes fully inside the grid) are skipped so the
-- output mesh stays manifold along the boundary.
--
-- The quad's winding is chosen so that 'quadNormal' points from the
-- @X3@ (inside) endpoint towards the @O3@ (outside) endpoint, i.e.
-- outward from the surface.

-- | Turn the whole classified grid into a list of per-slice quad lists.
--   Each outer element corresponds to one @i@-slice of the grid and
--   contains every 'Quad3' generated by the crossed edges whose four
--   sharing cubes have @i@ as their lowest cube index; the slices are
--   processed in parallel with 'parTraversable'.
cubesToQuads
    :: Grid3
    -> Vector (Vector (Vector XO3))   -- ^ Thresholded node labels
    -> Vector (Vector (Vector Vec3))  -- ^ Precomputed per-cube minimisers
    -> [[Quad3]]
cubesToQuads grid nodes minimisers =
    withStrategy (parTraversable rdeepseq) $
        map sliceQuads [0 .. iMaxCubes]
  where
    Grid3 _ (iMax, jMax, kMax) = grid
    -- Cube indices range over [0 .. iMax-1] (etc.) because classifyCubes
    -- drops the outermost node layer.
    iMaxCubes = iMax - 1
    jMaxCubes = jMax - 1
    kMaxCubes = kMax - 1

    -- A slice contains the quads whose owning edge lies in the x-range
    -- [i, i+1], i.e. the @i@-th x-edge. We also need the y- and z-edges
    -- that start at @x = i@; those are attributed to slice @i@ as well
    -- so every crossed edge is emitted exactly once.
    sliceQuads i = concat
        [ xEdgeQuads i
        , yEdgeQuads i
        , zEdgeQuads i
        ]

    -- X-aligned edges: from (i, j, k) to (i+1, j, k), for j in
        -- [0..jMax], k in [0..kMax]. The four cubes sharing such an
        -- edge are at cube indices (i, j', k') with
        -- j' in {j-1, j} ∩ [0..jMaxCubes] and
        -- k' in {k-1, k} ∩ [0..kMaxCubes].
        -- The cubes are listed in CCW order when viewed from +x
        -- (looking down the edge in the j-k plane) so they trace a
        -- proper loop around the edge, not a Z/bowtie pattern.
    xEdgeQuads i = concat
        [ let cubes = [ (i, j-1, k-1), (i, j, k-1), (i, j, k), (i, j-1, k) ]
          in emitQuadForEdge (IVec3 i j k) (IVec3 (i+1) j k) cubes
        | j <- [0 .. jMax], k <- [0 .. kMax]
        , edgeCrossed (IVec3 i j k) (IVec3 (i+1) j k)
        ]

    -- Y-aligned edges: from (i, j, k) to (i, j+1, k). The four sharing
        -- cubes are at (i', j, k') with i' in {i-1, i} and k' in {k-1, k}.
        -- CCW order when viewed from +y (i-k plane).
    yEdgeQuads i = concat
        [ let cubes = [ (i-1, j, k-1), (i, j, k-1), (i, j, k), (i-1, j, k) ]
          in emitQuadForEdge (IVec3 i j k) (IVec3 i (j+1) k) cubes
        | j <- [0 .. jMaxCubes], k <- [0 .. kMax]
        , i >= 1, i <= iMaxCubes
        , edgeCrossed (IVec3 i j k) (IVec3 i (j+1) k)
        ]

    -- Z-aligned edges: from (i, j, k) to (i, j, k+1). The four sharing
        -- cubes are at (i', j', k) with i' in {i-1, i} and j' in {j-1, j}.
        -- CCW order when viewed from +z (i-j plane).
    zEdgeQuads i = concat
        [ let cubes = [ (i-1, j-1, k), (i, j-1, k), (i, j, k), (i-1, j, k) ]
          in emitQuadForEdge (IVec3 i j k) (IVec3 i j (k+1)) cubes
        | j <- [0 .. jMax], k <- [0 .. kMaxCubes]
        , i >= 1, i <= iMaxCubes
        , edgeCrossed (IVec3 i j k) (IVec3 i j (k+1))
        ]

    -- Is the grid edge between two nodes crossed by the surface? An
    -- edge is crossed iff its two endpoint labels differ (one inside,
    -- one outside).
    edgeCrossed a b = nodeLabel a /= nodeLabel b

    nodeLabel (IVec3 i j k) = nodes ! i ! j ! k

    -- Build the quad for a crossed edge, given the list of (up to four)
    -- cube indices that share the edge. Only cubes that are fully in
    -- range (and thus have a precomputed minimiser) are kept; if fewer
    -- than four remain, the edge is on the boundary and is skipped.
    emitQuadForEdge a b cubeIdxs =
        let valid = [ (ci, cj, ck)
                    | (ci, cj, ck) <- cubeIdxs
                    , inCubeRange (ci, cj, ck)
                    ]
        in if length valid /= 4
            then []
            else [ makeQuad a b valid ]

    inCubeRange (i, j, k) =
        i >= 0 && i <= iMaxCubes &&
        j >= 0 && j <= jMaxCubes &&
        k >= 0 && k <= kMaxCubes

    -- Assemble the quad from the four cube minimisers. The four cubes
    -- are produced by 'emitQuadForEdge' in an order that traces a
    -- closed loop around the crossed edge, so the four vertices form a
    -- (possibly degenerate) quadrilateral. The winding may point either
    -- way; we orient the quad so that its normal points from the
    -- inside (@X3@) endpoint of the crossed edge towards the outside
    -- (@O3@) endpoint, i.e. outward from the surface. Degenerate
    -- quads (zero-area, where 'quadNormal' falls back to @(0,0,1)@)
    -- are left as-is.
    makeQuad :: IVec3 -> IVec3 -> [(Int, Int, Int)] -> Quad3
    makeQuad a b cubes =
        let ((i0, j0, k0), (i1, j1, k1), (i2, j2, k2), (i3, j3, k3)) = case cubes of
                (x0:x1:x2:x3:_) -> (x0, x1, x2, x3)
                _                -> error "DualContouring.makeQuad: expected four cubes"
            v0 = minimisers ! i0 ! j0 ! k0
            v1 = minimisers ! i1 ! j1 ! k1
            v2 = minimisers ! i2 ! j2 ! k2
            v3 = minimisers ! i3 ! j3 ! k3
            q = Quad3 v0 v1 v2 v3
            -- Outward direction: from the inside endpoint towards the
            -- outside endpoint of the crossed edge, in world space.
            outward = let pa = fromGrid3 grid a
                          pb = fromGrid3 grid b
                      in if nodeLabel a == X3 then pb -. pa else pa -. pb
            n = quadNormal q
        in if dotProduct n outward < 0 then flipQuad q else q

    flipQuad (Quad3 a' b' c' d') = Quad3 a' d' c' b'


-- * Connected components (reuse of the marching-cubes machinery)
--
-- $components
--
-- Dual contouring produces a quad mesh. To reuse the (well-tested)
-- per-slice union-find machinery of marching cubes, we split each quad
-- into two 'Triangle3's, run 'groupConnectedComponents' on the triangle
-- soup, then re-pack each component's triangles back into quads. This
-- is a small cost over working on quads directly, but it avoids
-- duplicating the parallel DSU code.

-- | Recover the 'Quad3's from a triangle soup by re-pairing consecutive
--   triangle pairs. Each 'Quad3' was split into exactly two triangles
--   by 'quadToTriangle3', so the round-trip is lossless up to winding.
regroupTrianglesAsQuads :: [[Triangle3]] -> [[Quad3]]
regroupTrianglesAsQuads = map go
  where
    go [] = []
    go (Triangle3 _ (a, b, c) : Triangle3 _ (_, _, d) : rest) =
        Quad3 a b c d : go rest
    go _ = []


-- * Numeric gradient helper

-- | Central-difference approximation of the gradient of a scalar field
--   @f : Vec3 -> Double@. The step size @h@ is in world units; a value
--   around @1e-4@ times the grid spacing usually works well. Use this
--   to build the gradient argument of 'dualContour' when you do not have
--   an analytic expression for @\nabla f@.
--
-- @
-- gradient = 'numericGradient3' f (1e-4 * gridSize)
-- surfaces = 'dualContour' grid f gradient
-- @
numericGradient3
    :: (Vec3 -> Double) -- ^ Scalar field
    -> Double           -- ^ Step size @h@
    -> Vec3             -- ^ Point at which to evaluate the gradient
    -> Vec3
numericGradient3 f h (Vec3 x y z) =
    let hx = Vec3 h 0 0
        hy = Vec3 0 h 0
        hz = Vec3 0 0 h
        p = Vec3 x y z
        dfdx = (f (p +. hx) - f (p -. hx)) / (2 * h)
        dfdy = (f (p +. hy) - f (p -. hy)) / (2 * h)
        dfdz = (f (p +. hz) - f (p -. hz)) / (2 * h)
    in Vec3 dfdx dfdy dfdz
