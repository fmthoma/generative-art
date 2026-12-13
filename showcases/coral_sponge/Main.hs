module Main (main) where
import Control.Monad (guard)
import Data.List (sortOn)
import Data.Ord (comparing)
import Geometry.Algorithms.Sampling
import Geometry.Algorithms.Sampling.Vogel
import System.Random.MWC
import Text.Printf
import qualified Data.Vector as V
import Geometry.Core
import Geometry.Algorithms.Delaunay
import Geometry.Algorithms.PerlinNoise
import Geometry.ThreeD
import Draw
import Draw.ThreeD
import qualified Graphics.Rendering.Cairo as C
import qualified PoissonDisc as PD
import Numerics.VectorAnalysis (grad)
import Debug.Trace (traceShowId)



picWidth, picHeight :: Num a => a
picWidth = 480
picHeight = 280

main :: IO ()
main = do
    --showcaseVoronoi
    --showcaseVoronoiSmall
    --showcaseVogel
    showcasePoissonDisc

showcaseVoronoi :: IO ()
showcaseVoronoi = do
    let width, height :: Num a => a
        width = 160
        height = 80
        count = (width * height) `div` 50

    gen <- initialize (V.fromList [width, height, count])
    let -- constructed so that we have roughly `count` points
        adaptiveRadius = sqrt (0.75 * width * height / fromIntegral count)
        bb = boundingBox [zero, Vec2 width height]
        poissonK = 4
        relax = V.toList . lloydRelaxation bb 1

        -- | Height of the terrain above the drawing plane.
        heightField :: Vec2 -> Double
        heightField p = 8 + 12 * perlin2 perlinParams p

        perlinParams :: PerlinParameters
        perlinParams = def { _perlinFrequency = 1 / 80, _perlinOctaves = 5, _perlinSeed = 42 }

        -- | Shift in xy direction given by two perlin noise fields, one for each
        -- direction. Both use the same parameters, but different seeds.
        perlinShift :: Vec2 -> Vec2
        perlinShift p = 8 *. Vec2 (perlin2 shiftParamsX p) (perlin2 shiftParamsY p)
          where
            shiftParamsX = def { _perlinFrequency = 1 / 80, _perlinOctaves = 2, _perlinSeed = 100 }
            shiftParamsY = def { _perlinFrequency = 1 / 80, _perlinOctaves = 2, _perlinSeed = 101 }

    points <- relax . relax . relax <$> poissonDisc gen bb adaptiveRadius poissonK

    let voronoi = enforceMinimumEdgeLength 1 <$> clipCellsToBox bb (voronoiCells (delaunayTriangulation points))

    let cells = bottomLevel <$> voronoi
        blocks = cellBlock heightField perlinShift <$> V.toList voronoi

    draw2d "voronoi" (V.toList cells)
    drawIsometric "voronoi" blocks
    export3D "voronoi" blocks

showcaseVoronoiSmall :: IO ()
showcaseVoronoiSmall = do
    let width, height :: Num a => a
        width = 20
        height = 20
        count = 3 * (width * height) `div` 50
    gen <- initialize (V.fromList [width, height, count])
    let -- constructed so that we have roughly `count` points
        adaptiveRadius = sqrt (0.75 * width * height / fromIntegral count)
        bb = boundingBox [zero, Vec2 width height]
        poissonK = 4
        relax = V.toList . lloydRelaxation bb 1

        -- | Height of the terrain above the drawing plane.
        heightField :: Vec2 -> Double
        heightField p = 8 + 12 * perlin2 perlinParams p

        perlinParams :: PerlinParameters
        perlinParams = def { _perlinFrequency = 1 / 40, _perlinOctaves = 5, _perlinSeed = 29 }

        -- | Shift in xy direction given by two perlin noise fields, one for each
        -- direction. Both use the same parameters, but different seeds.
        perlinShift :: Vec2 -> Vec2
        perlinShift p = 8 *. Vec2 (perlin2 shiftParamsX p) (perlin2 shiftParamsY p)
          where
            shiftParamsX = def { _perlinFrequency = 1 / 40, _perlinOctaves = 2, _perlinSeed = 100 }
            shiftParamsY = def { _perlinFrequency = 1 / 40, _perlinOctaves = 2, _perlinSeed = 101 }

    points <- relax . relax . relax <$> poissonDisc gen bb adaptiveRadius poissonK

    let voronoi = enforceMinimumEdgeLength 1 <$> clipCellsToBox bb (voronoiCells (delaunayTriangulation points))

    let cells = bottomLevel <$> voronoi
        blocks = cellBlock heightField perlinShift <$> V.toList voronoi
        baseBlocks = extrude (Vec3 0 0 0.05) . toPolygon3 . shrinkPolygon 0.05 <$> V.toList voronoi

    draw2d "voronoi-small" (V.toList cells)
    drawIsometric "voronoi-small" blocks
    export3D "voronoi-small" blocks
    export3D "voronoi-small-base" baseBlocks

showcaseVogel :: IO ()
showcaseVogel = do
    let width, height :: Num a => a
        width = 160
        height = 80
    let extents = boundingBox [Vec2 0 0, Vec2 width height]
        center = Vec2 (width/2) (height/2)
        seeds = filter (`insideBoundingBox` extents) $ vogel VogelSamplingParams
            { _vogelRadius = width / sqrt 2
            , _vogelCenter = center
            , _vogelDensity = 500 / width^2
            }
        delaunay = delaunayTriangulation seeds
        cells = V.toList $ enforceMinimumEdgeLength 1 <$> clipCellsToBox extents (voronoiCells delaunay)
        blocks = cellBlock
                (\vec -> 2 + 14 * exp (- 0.0005 * normSquare (vec -. center)))
                (\vec -> 0.5 * exp (- 0.001 * normSquare (vec -. center)) *. (vec -. center))
            <$> cells
    drawIsometric "vogel" blocks
    export3D "vogel" blocks

showcasePoissonDisc :: IO ()
showcasePoissonDisc = do
    let width, height :: Num a => a
        width = 160
        height = 80
    gen <- initialize (V.fromList [1237])

    let samplingField, heightField :: Vec2 -> Double
        samplingField p = exp (perlin2 perlinParams { _perlinOctaves = 3 } p)
        heightField p   = exp (perlin2 perlinParams { _perlinOctaves = 2 } p)

        perlinParams :: PerlinParameters
        perlinParams = def { _perlinFrequency = 1 / 25, _perlinSeed = 6 }

    let bb = boundingBox (Vec2 0 0, Vec2 width height)
        r0 = 5
        samplingProps = PD.PoissonDiscParams
            { _poissonShape = bb
            , _poissonRadius = r0 *. samplingField
            , _poissonK = 100
            }
    points <- fmap (\(v, _, _) -> v) <$> PD.poissonDisc gen samplingProps

    let voronoi = clipCellsToBox bb (voronoiCells (delaunayTriangulation points))
        cells = enforceMinimumEdgeLength 1 . shrinkPolygon 0.2 <$> voronoi
        blocks = cellBlock (10 *. heightField) ((-20) *. grad heightField) <$> V.toList cells
        baseBlocks = extrude (Vec3 0 0 0.1) . toPolygon3 . shrinkPolygon 0.025 <$> V.toList voronoi

    draw2d "poisson-disc" (bottomLevel <$> V.toList cells)
    drawIsometric "poisson-disc" blocks
    export3D "poisson-disc" blocks
    export3D "poisson-disc-base" baseBlocks

draw2d :: String -> [Polygon] -> IO ()
draw2d name cells = render (printf "coral-sponge_%s.svg" name) (round width) (round height) $ do
    C.setLineWidth 0.2
    for_ cells $ \cell -> do
        sketch cell
        C.stroke
  where
    (width, height) = (160, 80)--boundingBoxSize (boundingBox cells)


drawIsometric :: String -> [Solid] -> IO ()
drawIsometric name blocks = do
    let viewDirection = Vec3 1 1 1
        sortedFaces = sortOn (\face -> polygon3Centroid face `dotProduct` viewDirection) (concatMap solidFaces blocks)
        drawnFaces = [ (zOf (polygon3Centroid face), projection viewDirection face) | face <- sortedFaces ]
        zMax = maximum (fst <$> drawnFaces)
        bb2D = boundingBox (snd <$> drawnFaces)
        BoundingBox (Vec2 xMin yMin) (Vec2 xMax yMax) = bb2D
        margin = 20
        scaleFactor = min ((picWidth - 2 * margin) / (xMax - xMin)) ((picHeight - 2 * margin) / (yMax - yMin))
        Vec2 centerX centerY = boundingBoxCenter bb2D

    render (printf "coral-sponge_%s_3d.svg" name) picWidth picHeight $ do
        C.translate (picWidth / 2) (picHeight / 2)
        C.scale scaleFactor scaleFactor
        C.translate (- centerX) (- centerY)
        for_ drawnFaces $ \(z, polygon) -> cairoScope $ do
            sketch polygon
            setColor (viridis (z / zMax))
            C.fillPreserve
            setColor black
            C.setLineWidth 0.2
            C.stroke

export3D :: String -> [Solid] -> IO ()
export3D name blocks = do
    writeSolidsOBJ (printf "out/coral-sponge_%s.obj" name) blocks
    writeSolidsSTL (printf "out/coral-sponge_%s.stl" name) blocks

-- | A cell becomes a block: the cell polygon is shrunk and smoothed separately
-- for each level (see 'bottomLevel', 'middleLevel', 'topLevel'), and the
-- levels are stacked and connected with lofted walls. The bottom level lies on
-- the drawing plane, the top level on the height field (each vertex projected
-- individually), and the middle level halfway between bottom and top. The top
-- and middle levels are shifted in xy direction by their perlin noise fields
-- (see 'topShift', 'middleShift'), each polygon point individually, before
-- the points are translated in z direction. All levels need to have the same
-- number of corners, so the same number of Chaikin smoothing steps.
cellBlock :: (Vec2 -> Double) -> (Vec2 -> Vec2) -> Polygon -> Solid
cellBlock heightField shift cell =
    let levelAt heightScale level = Polygon3
            [ Vec3 x y z
            | v <- polygonCorners (level cell)
            , let Vec2 x y = v +. heightScale *. shift v
            , let z = heightScale * heightField v
            ]
        bottom = levelAt 0 bottomLevel
        h = max 0 . minimum $ [heightField (p +. 0.5 *. shift p) | p <- polygonCorners cell]
        middle1 = levelAt 0.4 (middleLevel h)
        middle2 = levelAt 0.6 (middleLevel h)
        top = levelAt 1 topLevel
        Solid walls = loft [bottom, middle1, middle2, top]
        Polygon3 bottomCorners = bottom
    in  Solid (Polygon3 (reverse bottomCorners) : top : walls)

bottomLevel, topLevel :: Polygon -> Polygon
bottomLevel cell = chaikin 0.25 . chaikin 0.1 $ cell
topLevel cell = chaikin 0.25 . chaikin 0.2 $ transform (scaleAround (polygonCentroid cell) 0.95) cell
middleLevel :: Double -> Polygon -> Polygon
middleLevel h cell = chaikin 0.33 . chaikin 0.33 $ transform (scaleAround (polygonCentroid cell) (middleShrinkFactor h cell)) cell

-- | Adaptive shrinking factor of the middle level. With @a = sqrt (polygon
-- area)@ the size of the polygon, and @h@ the height of the lowest shifted
-- point, the shrinking factor is a 'logistic' curve in @h\/a@, i.e. it
-- approaches 1 for flat blocks, and asymptotically approaches @minScale@
-- for large @h@.
middleShrinkFactor :: Double -> Polygon -> Double
middleShrinkFactor h cell = minScale + (1 - minScale) * logistic (-8) 1 (h / a)
  where
    minScale = 0.2
    a = sqrt (polygonArea cell)

-- | The logistic function, cf. <https://en.wikipedia.org/wiki/Logistic_function>:
-- @k@ is the growth rate (negative for a decreasing curve), and @x0@ the value of the midpoint.
--
-- > f(x) = 1 / (1 + exp (-k * (x - x0)))
logistic :: Double -> Double -> Double -> Double
logistic k x0 x = 1 / (1 + exp (-k * (x - x0)))

-- | Impose a minimum edge length on a polygon: every maximal run of
-- consecutive edges shorter than the minimum is cut away, together with
-- parts of the two adjacent edges, and replaced by a single new edge of
-- exactly the minimum length. The new edge bisects the directions of the
-- adjacent edges, so the two new corners have equal angles which are not
-- acute.
--
-- A short edge that sits between two convex corners cannot be cut this
-- way: the bisector edge would leave the polygon. Such edges are harmless
-- (the Chaikin smoothing rounds convex corners anyway) and are left
-- untouched. Microscopic edges (below a tenth of the minimum length) are
-- collapsed into a single corner instead; the shift is too small to be
-- visible.
--
-- Shorter edges cause very sharp corners which would survive even the
-- Chaikin smoothing, so this should be called on the cell polygons before
-- any other transformation. This is not idempotent: the shortened stubs
-- and convex leftovers it leaves behind would be attacked again by a
-- second call.
enforceMinimumEdgeLength :: Double -> Polygon -> Polygon
enforceMinimumEdgeLength minLen poly@(Polygon ps)
    | n < 3 = poly
    | otherwise = Polygon (mergeMicro epsilon (map fst (cutShortRuns minLen (zip ps (repeat True)))))
  where
    n = length ps
    epsilon = 0.1 * minLen

-- | A polygon corner, tagged 'True' if it is an original corner of the
-- polygon, and 'False' if it was created by a cut or a collapse. Only
-- edges between two original corners are ever cut, so the stubs left
-- behind by a cut are never cut again.
type TaggedCorner = (Vec2, Bool)

-- | Collapse every edge shorter than the given length into a single corner
-- at its midpoint, shortest first, until none is left. Corners move by at
-- most half the threshold, so for microscopic thresholds this is not
-- visible.
mergeMicro :: Double -> [Vec2] -> [Vec2]
mergeMicro epsilon = go
  where
    go qs = maybe qs go (mergeOne qs)

    mergeOne qs
        | m <= 3 || null short = Nothing
        | otherwise = Just (0.5 *. (b +. c) : drop 2 (take m (drop shortest (cycle qs))))
      where
        m = length qs
        at k = qs !! (k `mod` m)
        short = [ k | k <- [0 .. m - 1], normSquare (at (k + 1) -. at k) < epsilon ^ 2 ]
        shortest = minimumBy (comparing (\k -> normSquare (at (k + 1) -. at k))) short
        b = at shortest
        c = at (shortest + 1)

-- | Replace every maximal run of consecutive edges that are shorter than
-- the minimum edge length by a single new edge, cutting into the two
-- adjacent edges (see 'cutShortEdge'). Runs are processed one after
-- another; a run whose cut does not fit is left untouched, unless it is a
-- single microscopic edge, which is collapsed instead: for convex or
-- degenerate corners no cut exists at all, and the collapse is too small
-- to be visible.
cutShortRuns :: Double -> [TaggedCorner] -> [TaggedCorner]
cutShortRuns minLen = go 0
  where
    epsilon = 0.1 * minLen

    go :: Int -> [TaggedCorner] -> [TaggedCorner]
    go from qs = case findRun from qs of
        Nothing -> qs
        Just (i, k) -> case cutRun qs i k of
            Just (b', c') ->
                go 2 (b' : c' : drop (k + 1) (take m (drop i (cycle qs))))
            Nothing
                | k == 1, m > 3, normSquare (fst (at (i + 1)) -. fst (at i)) < epsilon ^ 2 ->
                    go 1 ((0.5 *. (fst (at i) +. fst (at (i + 1))), False) : drop 2 (take m (drop i (cycle qs))))
                | otherwise ->
                    go (i + k) qs
          where
            m = length qs
            at j = qs !! (j `mod` m)

    -- Find the first run of consecutive short edges between two original
    -- corners each, starting the search at edge @from@ (edges are indexed
    -- cyclically, edge @i@ connecting corners @i@ and @i + 1@). Returns
    -- the index of the first edge and the length of the run.
    findRun :: Int -> [TaggedCorner] -> Maybe (Int, Int)
    findRun from qs = case [ i | i <- [from .. m - 1], isCandidate i ] of
        [] -> Nothing
        (i : _) -> Just (i, grow i 1)
      where
        m = length qs
        at k = qs !! (k `mod` m)
        isCandidate i = isShort i && snd (at i) && snd (at (i + 1))
        isShort i = normSquare (fst (at (i + 1)) -. fst (at i)) < (0.999 * minLen) ^ 2
        grow i k
            | k >= m - 2 = k
            | isCandidate (i + k) = grow i (k + 1)
            | otherwise = k

    -- Cut away the run of edges @i@ to @i + k - 1@ (corners @i@ to
    -- @i + k@), replacing them with a single new edge.
    cutRun :: [TaggedCorner] -> Int -> Int -> Maybe (TaggedCorner, TaggedCorner)
    cutRun qs i k = do
        let m = length qs
            at j = qs !! (j `mod` m)
        (b', c') <- cutShortEdge minLen (fst (at (i - 1))) (fst (at i)) (fst (at (i + k))) (fst (at (i + k + 1)))
        pure ((b', False), (c', False))

-- | Cut away the short edge @b – c@ -- or a whole run of consecutive short
-- edges, with @b@ and @c@ its first and last corner -- and replace it with
-- a longer edge @b' – c'@ of exactly the minimum edge length, where
-- @b\'@ lies on the edge @a – b@ and @c\'@ on the edge @c – d@. The
-- direction of the new edge bisects the directions of the two adjacent
-- edges, hence the new edge makes equal angles with both, which avoids
-- acute corners.
--
-- The cut must fit into the adjacent edges: @b'@ and @c'@ must lie between
-- their endpoints. The remaining stubs may end up shorter than the minimum
-- edge length. Fails if no such cut exists, e.g. when the short edge sits
-- between two convex corners and the bisector edge would leave the polygon.
cutShortEdge :: Double -> Vec2 -> Vec2 -> Vec2 -> Vec2 -> Maybe (Vec2, Vec2)
cutShortEdge minLen a b c d = do
    let e1 = b -. a
        e2 = d -. c
        len1 = norm e1
        len2 = norm e2
    guard (len1 > eps)
    guard (len2 > eps)
    let d1 = e1 /. len1 -- direction of the edge a – b
        d2 = e2 /. len2 -- direction of the edge c – d
        bis = d1 +. d2
    guard (norm bis > eps) -- adjacent edges doubling back on each other
    let u = bis /. norm bis -- bisector of the adjacent edge directions
        -- Solve @c' -. b' = minLen *. u@ with @b' = b -. t *. d1@ and @c' = c +. s *. d2@.
        w = minLen *. u +. (b -. c)
        discriminant = cross d2 d1
    guard (abs discriminant > eps) -- adjacent edges parallel to each other
    let t = cross d2 w /. discriminant
        s = cross w d1 /. discriminant
    -- The cuts must fit into the adjacent edges; the remaining stubs
    -- may end up shorter than the minimum edge length.
    guard (t >= 0 && t <= len1)
    guard (s >= 0 && s <= len2)
    pure (b -. t *. d1, c +. s *. d2)
  where
    eps = 1e-9

polygonCorners :: Polygon -> [Vec2]
polygonCorners (Polygon ps) = ps

solidFaces :: Solid -> [Polygon3]
solidFaces (Solid faces) = faces

polygon3Centroid :: Polygon3 -> Vec3
polygon3Centroid (Polygon3 ps) = (1 / fromIntegral (length ps)) *. vsum ps

toPolygon3 :: Polygon -> Polygon3
toPolygon3 (Polygon ps) = Polygon3 [ Vec3 x y 0 | Vec2 x y <- ps ]

zOf :: Vec3 -> Double
zOf (Vec3 _ _ z) = z

chaikin :: Double -> Polygon -> Polygon
chaikin _ (Polygon []) = Polygon []
chaikin lambda (Polygon ps@(p:_)) = Polygon $ concat
    [ [c, b]
    | (a, d) <- zip ps (tail ps ++ [p])
    , let b = lambda *. a +. (1-lambda) *. d
    , let c = (1-lambda) *. a +. lambda *. d
    ]
