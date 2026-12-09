module Geometry.Algorithms.Triangulate (
    triangulate
  , triangulate3
) where



import Data.List
import Data.Ord

import Geometry.Core
import Util



-- $setup
-- >>> import Draw
-- >>> import qualified Graphics.Rendering.Cairo as C


-- | Split a polygon into a number of triangles.
--
-- Triangulations often make things easier to handle. For example, you may not know
-- the formula to calculate the area of a polygon. But if you know the area of a
-- triangle, then you can calculate the area by summing up the area of the
-- triangulated pieces.
--
-- <<docs/haddock/Geometry/Algorithms/Triangulate/triangulate.svg>>
--
-- === __(image code)__
-- >>> :{
-- haddockRender "Geometry/Algorithms/Triangulate/triangulate.svg" 240 210 $ \_ -> do
--     let polygon = Polygon [Vec2 10 74, Vec2 130 10, Vec2 140 143, Vec2 199 94, Vec2 232 175, Vec2 188 203, Vec2 35 133, Vec2 103 68]
--         triangles = triangulate polygon
--     C.setLineJoin C.LineJoinRound
--     for_ (zip [0..] triangles) $ \(i, triangle) -> cairoScope $ do
--         sketch triangle
--         setColor (mma i)
--         C.fillPreserve
--         C.stroke
--     cairoScope $ do
--         C.setLineWidth 2
--         setColor black
--         sketch polygon
--         C.stroke
-- :}
-- Generated file: size 4KB, crc32: 0xf8dda52c
triangulate :: Polygon -> [Polygon]
triangulate polygon = case clipEar polygon of
    (ear, Nothing) -> [ear]
    (ear, Just rest) -> ear : triangulate rest

isEar :: Polygon -> PolygonOrientation -> [Vec2] -> Bool
isEar candidate parentOrientation forbiddenPoints
  = not (any (\r -> pointInPolygon r candidate) forbiddenPoints)
    && parentOrientation == polygonOrientation candidate

-- | Ear-clipping algorithm – find an isolated triangle we can cut off. Meant to
-- be iterated until the input is fully triangulated. Probably terrible
-- performance for large polygons.
clipEar :: Polygon -> (Polygon, Maybe Polygon)
clipEar parentPolygon = go parentPolygon
  where
    parentOrientation = polygonOrientation parentPolygon
    bestEar [] = bugError "Triangulate.clipEar" "No ears to cut off"
    bestEar xs = maximumBy (\(e1,_,_) (e2,_,_) -> comparing polygonArea e1 e2) xs
    onlyEars (candidate, forbiddenPoints, _) = isEar candidate parentOrientation forbiddenPoints

    go lastEar@(Polygon [_,_,_]) = (lastEar, Nothing)
    go polygon@(Polygon (_:_:_:_)) = case (bestEar . filter onlyEars . triples) polygon of
        (ear, _, remainder) -> (ear, Just remainder)
    go _other = error "oh no"

triples :: Polygon -> [(Polygon, [Vec2], Polygon)]
triples (Polygon ps)
  = map (\(p:x:q:rest) -> (Polygon [p,x,q], rest, Polygon (p:q:rest))) (rotations ps)

-- | All rotations of a list.
rotations :: [a] -> [[a]]
rotations = go []
  where
    go _ [] = []
    go xs (y:ys) = let xs' = xs ++ [y]
                       rotation = y:ys ++ xs
                   in rotation : go xs' ys



-- | Triangulate a 3D polygon with ear clipping, e.g. to export a 'Solid' as
-- STL (see @Draw.ThreeD.writeSolidsSTL@).
--
-- Since 3D polygons are not necessarily planar, the polygon is first projected
-- onto the plane of its @newellNormal@ (its best-fit plane), where ears are
-- found as in 'triangulate'. Among all valid ears, the one whose triangle
-- normal deviates least from the polygon\'s plane is cut off first. For planar
-- polygons this makes no difference (all ears deviate equally, so the largest
-- one wins, as in 'triangulate'); for non-planar polygons it minimizes the
-- deviation of the triangulated surface from the polygon\'s plane.
--
-- Degenerate polygons (fewer than 3 corners, or zero area, e.g. from
-- extruding with a zero vector) contribute no triangles.
--
-- Each triangle\'s normal is a unit vector oriented according to the
-- polygon\'s winding order (right-hand rule), as required by the STL format.
--
-- >>> length (triangulate3 (Polygon3 [Vec3 0 0 0, Vec3 1 0 0, Vec3 1 1 0, Vec3 0 1 0]))
-- 2
--
-- >>> all (\t -> _triNormal t == Vec3 0 0 1) (triangulate3 (Polygon3 [Vec3 0 0 0, Vec3 1 0 0, Vec3 1 1 0, Vec3 0 1 0]))
-- True
--
-- >>> length (triangulate3 (Polygon3 [Vec3 0 0 0, Vec3 2 0 0, Vec3 2 1 0, Vec3 1 1 0, Vec3 1 2 0, Vec3 0 2 0]))
-- 4
--
-- Non-planar polygons are supported:
--
-- >>> length (triangulate3 (Polygon3 [Vec3 0 0 0, Vec3 1 0 0, Vec3 1 1 0, Vec3 0 1 1]))
-- 2
triangulate3 :: Polygon3 -> [Triangle3]
triangulate3 (Polygon3 ps)
    | length ps < 3 = []
    | norm planeNormal < 1e-12 = []
    | otherwise = go (zip ps projectedPs)
  where
    planeNormal = newellNormal ps
    planeNormalHat = planeNormal /. norm planeNormal
    projectedPs = projection planeNormal ps :: [Vec2]
    parentOrientation = polygonOrientation (Polygon projectedPs)

    -- Repeatedly cut off the best ear until only one triangle is left.
    go [(v0, _), (v1, _), (v2, _)] = [triangle3 (v0, v1, v2)]
    go vs = case filter onlyEars (candidateEars vs) of
        [] -> bugError "Triangulate.triangulate3" "No ears to cut off"
        ears ->
            let (ear, _, _, remainder) = maximumBy (comparing earQuality) ears
            in triangle3 ear : go remainder

    -- All cyclic triples of the polygon: (ear corners, ear as projected 2D polygon,
    -- remaining corners as projected 2D points, remaining polygon).
    candidateEars vs =
        [ ( (v0, v1, v2), Polygon [p2, x2, q2], rest2, p : q : rest )
        | (p@(v0, p2)) : (v1, x2) : (q@(v2, q2)) : rest <- rotations vs
        , let rest2 = map snd rest
        ]

    -- An ear is valid if it is convex (matches the orientation of the full
    -- polygon), not degenerate, and contains no other corners of the polygon.
    onlyEars ((v0, v1, v2), ear2D, rest2, _) =
           polygonOrientation ear2D == parentOrientation
        && norm (rawNormal (v0, v1, v2)) > 1e-12
        && not (any (`pointInPolygon` ear2D) rest2)

    -- Ear quality: minimal deviation of the ear\'s triangle normal from the
    -- polygon\'s plane, preferring larger ears to break ties.
    earQuality (ear, ear2D, _, _) =
        ( unitNormal3 ear `dotProduct` planeNormalHat
        , polygonArea ear2D
        )

    triangle3 ear = Triangle3 (unitNormal3 ear) ear

    rawNormal (v0, v1, v2) = crossProduct3 (v1 -. v0) (v2 -. v0)

    -- Outward unit normal of a triangle, following the winding order (right-hand
    -- rule). Falls back to the +Z axis for degenerate triangles, like the marching
    -- cubes STL export does.
    unitNormal3 ear =
        let n = rawNormal ear
        in if norm n > 1e-12 then n /. norm n else Vec3 0 0 1

-- | Area-weighted average normal of a polygon (Newell\'s method). For planar
-- polygons this is the plane normal (up to a factor of twice the enclosed
-- area); for non-planar polygons it spans the best-fit plane. The normal
-- follows the polygon\'s winding order (right-hand rule).
newellNormal :: [Vec3] -> Vec3
newellNormal ps = foldl' (+.) zero (zipWith crossProduct3 ps (drop 1 (ps ++ take 1 ps)))
