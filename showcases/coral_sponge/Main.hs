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
        poissonBB = boundingBox [zero, Vec2 width height]
        poissonK = 4
        relax = V.toList . lloydRelaxation poissonBB 1
    points <- relax . relax . relax <$> poissonDisc gen poissonBB adaptiveRadius poissonK

    let voronoi = voronoiCells $ delaunayTriangulation points

    render "coral-sponge.svg" width height $ do
        C.setLineWidth 0.2
        for_ voronoi $ \cell -> do
            sketch cell
            C.stroke
