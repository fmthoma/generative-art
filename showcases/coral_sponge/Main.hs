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
width = 160
height = 80

picWidth, picHeight :: Num a => a
picWidth = 480
picHeight = 280

count :: Integral a => a
count = (width * height) `div` 50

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
        viewDirection = Vec3 1 1 1
        sortedFaces = sortOn (\face -> polygon3Centroid face `dotProduct` viewDirection) (concatMap solidFaces blocks)
        drawnFaces = [ (zOf (polygon3Centroid face), projection viewDirection face) | face <- sortedFaces ]
        zMax = maximum (fst <$> drawnFaces)
        bb2D = boundingBox (snd <$> drawnFaces)
        BoundingBox (Vec2 xMin yMin) (Vec2 xMax yMax) = bb2D
        margin = 20
        scaleFactor = min ((picWidth - 2 * margin) / (xMax - xMin)) ((picHeight - 2 * margin) / (yMax - yMin))
        Vec2 centerX centerY = boundingBoxCenter bb2D

    render "coral-sponge.svg" width height $ do
        C.setLineWidth 0.2
        for_ cells $ \cell -> do
            sketch cell
            C.stroke

    render "coral-sponge-3d.svg" picWidth picHeight $ do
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

    for_ (zip [0 :: Int ..] blocks) $ \(i, block) -> do
        writeSolidSTL (printf "out/coral_sponge_%03d.stl" i) block
        writeSolidOBJ (printf "out/coral_sponge_%03d.obj" i) block

-- | Height of the terrain above the drawing plane.
heightField :: Vec2 -> Double
heightField p = 8 + 16 * perlin2 perlinParams p

perlinParams :: PerlinParameters
perlinParams = def { _perlinFrequency = 1 / 80, _perlinOctaves = 5, _perlinSeed = 42 }

-- | Gradient of the height field, by central differences.
heightGradient :: Vec2 -> Vec2
heightGradient (Vec2 x y) = Vec2
    (slope (Vec2 (x + epsilon) y) (Vec2 (x - epsilon) y))
    (slope (Vec2 x (y + epsilon)) (Vec2 x (y - epsilon)))
  where
    epsilon = 0.5
    slope p q = (heightField p - heightField q) / (2 * epsilon)

-- | A cell becomes a block: the cell polygon is shrunk and smoothed
-- separately for each level (see 'bottomLevel', 'middleLevel', 'topLevel'),
-- and the levels are stacked and connected with lofted walls. The bottom level
-- lies on the drawing plane, the top level on the tangential plane of the
-- height field at the cell center, and the middle level halfway between bottom
-- and top. All levels need to have the same number of corners, so the same
-- number of Chaikin smoothing steps.
cellBlock :: Polygon -> Solid
cellBlock cell =
    let Vec2 centerX centerY = polygonCentroid cell
        Vec2 gradientX gradientY = heightGradient (Vec2 centerX centerY)
        planeHeight x y = heightField (Vec2 centerX centerY) + gradientX * (x - centerX) + gradientY * (y - centerY)
        levelAt heightScale level = Polygon3
            [ Vec3 x y (heightScale * planeHeight x y)
            | Vec2 x y <- polygonCorners (level cell)
            ]
        bottom = levelAt 0 bottomLevel
        middle = levelAt 0.5 middleLevel
        top = levelAt 1 topLevel
        Solid walls = loft [bottom, middle, top]
        Polygon3 bottomCorners = bottom
    in  Solid (Polygon3 (reverse bottomCorners) : top : walls)

bottomLevel, middleLevel, topLevel :: Polygon -> Polygon
bottomLevel = chaikin 0.25 . chaikin 0.1 . shrinkPolygon 0.5
middleLevel cell = chaikin 0.33 . chaikin 0.33 $ transform (scaleAround (polygonCentroid cell) 0.33) cell
topLevel = chaikin 0.25 . chaikin 0.2 . shrinkPolygon 0.2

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
