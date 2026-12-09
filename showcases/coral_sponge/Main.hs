module Main (main) where
import Data.List (sortOn)
import Geometry.Algorithms.Sampling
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



width, height :: Num a => a
width = 20
height = 20

picWidth, picHeight :: Num a => a
picWidth = 480
picHeight = 280

count :: Integral a => a
count = 3 * (width * height) `div` 50

main :: IO ()
main = do
    gen <- initialize (V.fromList [width, height, count])
    let -- constructed so that we have roughly `count` points
        adaptiveRadius = sqrt (0.75 * width * height / fromIntegral count)
        bb = boundingBox [zero, Vec2 width height]
        poissonK = 4
        relax = V.toList . lloydRelaxation bb 1
    points <- relax . relax . relax <$> poissonDisc gen bb adaptiveRadius poissonK

    let voronoi = clipCellsToBox bb $ voronoiCells $ delaunayTriangulation points

    let cells = bottomLevel <$> voronoi
        blocks = cellBlock <$> V.toList voronoi

    render "coral-sponge.svg" width height $ do
        C.setLineWidth 0.2
        for_ cells $ \cell -> do
            sketch cell
            C.stroke

    drawIsometric "voronoi" blocks
    export3D "voronoi" blocks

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

    render (printf "coral-sponge-%s-3d.svg" name) picWidth picHeight $ do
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
export3D name blocks = for_ (zip [0 :: Int ..] blocks) $ \(i, block) -> do
        writeSolidSTL (printf "out/coral_sponge_%s_%03d.stl" name i) block
        writeSolidOBJ (printf "out/coral_sponge_%s_%03d.obj" name i) block

-- | Height of the terrain above the drawing plane.
heightField :: Vec2 -> Double
heightField p = 8 + 12 * perlin2 perlinParams p

perlinParams :: PerlinParameters
perlinParams = def { _perlinFrequency = 1 / 40, _perlinOctaves = 5, _perlinSeed = 29 }

-- | Perlin noise fields that shift the top and middle level in xy direction,
-- respectively.
topShift, middleShift :: Vec2 -> Vec2
topShift = perlinShift 8
middleShift = perlinShift 4

-- | Shift in xy direction given by two perlin noise fields, one for each
-- direction. Both use the same parameters, but different seeds.
perlinShift :: Double -> Vec2 -> Vec2
perlinShift strength p = strength *. Vec2 (perlin2 shiftParamsX p) (perlin2 shiftParamsY p)
  where
    shiftParamsX = def { _perlinFrequency = 1 / 40, _perlinOctaves = 2, _perlinSeed = 100 }
    shiftParamsY = def { _perlinFrequency = 1 / 40, _perlinOctaves = 2, _perlinSeed = 101 }

-- | The logistic function, cf. <https://en.wikipedia.org/wiki/Logistic_function>:
-- @k@ is the growth rate (negative for a decreasing curve), and @x0@ the value of the midpoint.
--
-- > f(x) = 1 / (1 + exp (-k * (x - x0)))
logistic :: Double -> Double -> Double -> Double
logistic k x0 x = 1 / (1 + exp (-k * (x - x0)))

-- | A cell becomes a block: the cell polygon is shrunk and smoothed separately
-- for each level (see 'bottomLevel', 'middleLevel', 'topLevel'), and the
-- levels are stacked and connected with lofted walls. The bottom level lies on
-- the drawing plane, the top level on the height field (each vertex projected
-- individually), and the middle level halfway between bottom and top. The top
-- and middle levels are shifted in xy direction by their perlin noise fields
-- (see 'topShift', 'middleShift'), each polygon point individually, before
-- the points are translated in z direction. All levels need to have the same
-- number of corners, so the same number of Chaikin smoothing steps.
cellBlock :: Polygon -> Solid
cellBlock cell =
    let levelAt heightScale shift level = Polygon3
            [ Vec3 x y (heightScale * heightField (Vec2 x y))
            | Vec2 x y <- map (\p -> p +. shift p) (polygonCorners (level cell))
            ]
        bottom = levelAt 0 (const zero) bottomLevel
        middle = levelAt 0.5 middleShift middleLevel
        top = levelAt 1 topShift topLevel
        Solid walls = loft [bottom, middle, top]
        Polygon3 bottomCorners = bottom
    in  Solid (Polygon3 (reverse bottomCorners) : top : walls)

bottomLevel, middleLevel, topLevel :: Polygon -> Polygon
bottomLevel cell = chaikin 0.25 . chaikin 0.1 $ transform (scaleAround (polygonCentroid cell) 0.95) cell
middleLevel cell = chaikin 0.33 . chaikin 0.33 $ transform (scaleAround (polygonCentroid cell) (middleShrinkFactor cell)) cell
topLevel cell = chaikin 0.25 . chaikin 0.2 $ transform (scaleAround (polygonCentroid cell) 0.9) cell

-- | Adaptive shrinking factor of the middle level. With @a = sqrt (polygon
-- area)@ the size of the polygon, and @h@ the height of the lowest shifted
-- point, the shrinking factor is a 'logistic' curve in @h\/a@, with carrying
-- capacity 3\/4, growth rate -2, and midpoint 1:
--
-- > s = 1/4 + 3/4 * f (h/a)
--
-- i.e. it approaches 1 for flat blocks, and asymptotically approaches 1\/4
-- for large @h@. It stays below the upper bound @min 1 (a\/h)@ as long as that
-- bound is above the 1\/4 floor (up to @h ≈ 4a@); for taller blocks, the 1\/4
-- asymptote takes over.
--
-- The height @h@ is estimated by applying the middle level\'s shift field to
-- the corners of the unshrunk polygon: the shrunk polygon\'s corners would
-- introduce a circular dependency, since the shrinking factor depends on @h@.
middleShrinkFactor :: Polygon -> Double
middleShrinkFactor cell = minScale + (1 - minScale) * logistic (-10) 0.5 (h / a)
  where
    minScale = 0.2
    a = sqrt (polygonArea cell)
    h = max 0 . minimum $ [0.5 * heightField (p +. middleShift p) | p <- polygonCorners cell]

polygonCorners :: Polygon -> [Vec2]
polygonCorners (Polygon ps) = ps

solidFaces :: Solid -> [Polygon3]
solidFaces (Solid faces) = faces

polygon3Centroid :: Polygon3 -> Vec3
polygon3Centroid (Polygon3 ps) = (1 / fromIntegral (length ps)) *. vsum ps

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
