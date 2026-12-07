module Main (main) where
import Geometry.Algorithms.Sampling
import System.Random.MWC
import qualified Data.Vector as V
import Geometry.Core
import Geometry.Algorithms.Delaunay
import Draw
import qualified Graphics.Rendering.Cairo as C



width, height :: Num a => a
width = 160
height = 80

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

    let cells = chaikin 0.25 . chaikin 0.1 . shrinkPolygon 0.5 <$> voronoi

    render "coral-sponge.svg" width height $ do
        C.setLineWidth 0.2
        for_ cells $ \cell -> do
            sketch cell
            C.stroke

chaikin :: Double -> Polygon -> Polygon
chaikin _ (Polygon []) = Polygon []
chaikin lambda (Polygon ps@(p:_)) = Polygon $ concat
    [ [c, b]
    | (a, d) <- zip ps (tail ps ++ [p])
    , let b = lambda *. a +. (1-lambda) *. d
    , let c = (1-lambda) *. a +. lambda *. d
    ]
