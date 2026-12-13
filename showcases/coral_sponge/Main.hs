module Main (main) where
import Data.List (sortOn)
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

    let voronoi = clipCellsToBox bb $ voronoiCells $ delaunayTriangulation points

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

    let voronoi = clipCellsToBox bb $ voronoiCells $ delaunayTriangulation points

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
        cells = V.toList $ clipCellsToBox extents $ voronoiCells delaunay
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

    let voronoi = clipCellsToBox bb $ voronoiCells $ delaunayTriangulation points
        cells = bottomLevel <$> voronoi
        blocks = cellBlock (10 *. heightField) ((-20) *. grad heightField) <$> V.toList voronoi

    draw2d "poisson-disc" (V.toList cells)
    drawIsometric "poisson-disc" blocks
    export3D "poisson-disc" blocks

draw2d :: String -> [Polygon] -> IO ()
draw2d name cells = render (printf "coral-sponge_%s.svg" name) (round width) (round height) $ do
    C.setLineWidth 0.2
    for_ cells $ \cell -> do
        sketch cell
        C.stroke
  where
    (width, height) = boundingBoxSize (boundingBox cells)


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
bottomLevel cell = chaikin 0.25 . chaikin 0.1 $ transform (scaleAround (polygonCentroid cell) 0.95) cell
topLevel cell = chaikin 0.25 . chaikin 0.2 $ transform (scaleAround (polygonCentroid cell) 0.9) cell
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
