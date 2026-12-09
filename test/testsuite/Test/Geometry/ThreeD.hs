module Test.Geometry.ThreeD (tests) where

import Data.List (isInfixOf, isPrefixOf, sort)
import Graphics.Rendering.Cairo as Cairo hiding (transform)

import Draw
import Draw.ThreeD (writeOBJ, writeSolidsOBJ, writeSolidsSTL)
import Geometry.Algorithms.Triangulate (triangulate3)
import Geometry.Core
import Geometry.ThreeD

import Test.TastyAll



tests :: TestTree
tests = testGroup "ThreeD.hs"
    [ test_mat3SemigroupAssociativity
    , test_mat3Inverse
    , test_mempty
    , test_transformationInvertibility
    , test_multipleRotationsAddAngles
    , test_rotationsPreserveNorm
    , test_rotateZ
    , test_rotateAroundAxis
    , test_mirrorAlongPlane
    , test_transformNormal3
    , test_extrudeVisual
    , test_loftVisual
    , test_stlExport
    , test_objExport
    ]

test_mat3SemigroupAssociativity :: TestTree
test_mat3SemigroupAssociativity = testProperty "(a <> b) <> c == a <> (b <> c)" $ forAll genMat3 $ \a ->
    forAll genMat3 $ \b ->
    forAll genMat3 $ \c ->
        approxEqual (Tolerance 1e-5) ((a <> b) <> c) (a <> (b <> c))

test_mat3Inverse :: TestTree
test_mat3Inverse = testProperty "inverse m <> m == mempty" $ forAll genInvertibleMat3 $ \m ->
    approxEqual (Tolerance 1e-5) (inverse m <> m) mempty

test_mempty :: TestTree
test_mempty = testProperty "mempty does nothing" $ \v -> (transform3 mempty v :: Vec3) === v

test_transformationInvertibility :: TestTree
test_transformationInvertibility = testProperty "Transformations are invertible" $
    forAll genTransformation3 $ \trafo ->
    forAll genVec3 $ \v ->
        approxEqual (Tolerance 1e-5) (transform3 (inverse trafo) (transform3 trafo v)) v

test_multipleRotationsAddAngles :: TestTree
test_multipleRotationsAddAngles = testProperty "Multiple rotations add angles" $ \angle1 angle2 ->
    forAll genVec3 $ \v ->
        approxEqual (Tolerance 1e-10) (transform3 (rotateZ angle1 <> rotateZ angle2) v) (transform3 (rotateZ (angle1 +. angle2)) v)

test_rotationsPreserveNorm :: TestTree
test_rotationsPreserveNorm = testProperty "Rotations preserve norms" $ \angle ->
    forAll genVec3 $ \v ->
        norm (transform3 (rotateX angle <> rotateY angle <> rotateZ angle) v) ~== norm v

test_rotateZ :: TestTree
test_rotateZ = testGroup "rotateZ"
    [ testCase "90° map the X axis to the Y axis" $
        assertApproxEqual "" (ExpectedWithin 1e-10 (Vec3 0 1 0)) (Actual (transform3 (rotateZ (deg 90)) (Vec3 1 0 0)))
    ]

test_rotateAroundAxis :: TestTree
test_rotateAroundAxis = testGroup "rotateAroundAxis"
    [ testCase "Rotation about the Z axis is rotateZ" $
        assertApproxEqual "" (ExpectedWithin 1e-10 (Vec3 0 1 0)) (Actual (transform3 (rotateAroundAxis (Vec3 0 0 5) (Vec3 0 0 2) (deg 90)) (Vec3 1 0 0)))
    , testCase "180° about a pivot" $
        assertApproxEqual "" (ExpectedWithin 1e-10 (Vec3 0 0 0)) (Actual (transform3 (rotateAroundAxis (Vec3 1 0 0) (Vec3 0 0 1) (deg 180)) (Vec3 2 0 0)))
    ]

test_mirrorAlongPlane :: TestTree
test_mirrorAlongPlane = testGroup "mirrorAlongPlane"
    [ testProperty "Points on the mirror plane are fixed" $
        forAll genVec3 $ \support ->
        forAll genNonZeroVec3 $ \normal ->
        forAll genVec3 $ \u ->
            let nSq = normal `dotProduct` normal
                uInPlane = u -. ((u `dotProduct` normal) / nSq) *. normal
                p = support +. uInPlane
            in  p ~== transform3 (mirrorAlongPlane support normal) p
    , testProperty "Mirroring flips the normal component" $
        forAll genVec3 $ \support ->
        forAll genNonZeroVec3 $ \normal ->
        forAll genVec3 $ \u ->
        forAll (choose (-10, 10)) $ \distance ->
            let nHat = normal /. norm normal
                uInPlane = u -. (u `dotProduct` nHat) *. nHat
                p = support +. uInPlane
            in  (p +. distance *. nHat) ~== transform3 (mirrorAlongPlane support normal) (p -. distance *. nHat)
    ]

test_transformNormal3 :: TestTree
test_transformNormal3 = testProperty "Transformed normals stay perpendicular to the transformed plane" $
    forAll genTransformation3 $ \trafo ->
    forAll genNonZeroVec3 $ \normal ->
    forAll genVec3 $ \u ->
    forAll genVec3 $ \p ->
        let nHat = normal /. norm normal
            uInPlane = u -. (u `dotProduct` nHat) *. nHat
            q = p +. uInPlane
        in  approxEqual (Tolerance 1e-5)
                (transformNormal3 trafo nHat `dotProduct` (transform3 trafo q -. transform3 trafo p))
                0



-- | Isometric view direction: looking along the diagonal of the unit cube
-- foreshortens all three coordinate axes by the same factor. The projection
-- plane is the plane through the origin perpendicular to this direction.
isometricDirection :: Vec3
isometricDirection = Vec3 1 1 1

-- | Project 3D geometry isometrically onto a 2D drawing plane.
isometric :: Projection a b => a -> b
isometric = projection isometricDirection

-- | Regular hexagon of the given radius, centered around the origin.
regularHexagon :: Double -> Polygon3
regularHexagon radius = Polygon3
    [ Vec3 (radius * cos a) (radius * sin a) 0
    | k <- [0 .. 5 :: Int]
    , let a = fromIntegral k * pi / 3
    ]

-- | Regular hexagon of the given radius, rotated around the Z axis, with its
-- center at the given height above the drawing plane.
hexagonAt :: Double -> Angle -> Double -> Polygon3
hexagonAt radius rotation z =
    transform3 (translate3 (Vec3 0 0 z) <> rotateZ rotation) (regularHexagon radius)

test_extrudeVisual :: TestTree
test_extrudeVisual = testVisual "Extrude a polygon along a vector" 420 360 "docs/geometry/threed/extrude" $ \_ -> do
    let polygon = transform3 (rotateX (deg 25)) (regularHexagon 50)
        vec = Vec3 30 (-50) 95
        Solid (bottom : top : walls) = extrude vec polygon

    setFontSize 14
    setColor black
    moveTo 10 30
    showText "extrude vec polygon"

    Cairo.translate 210 225

    for_ walls $ \wall -> cairoScope $ do
        setColor (mma 2)
        setLineWidth 0.8
        sketch (isometric wall)
        strokePreserve
        setColor (mma 2 `withOpacity` 0.2)
        fill

    let drawFace color face = cairoScope $ do
            setColor color
            setLineWidth 1.5
            sketch (isometric face)
            strokePreserve
            setColor (color `withOpacity` 0.15)
            fill
    drawFace (mma 0) bottom
    drawFace (mma 1) top

    -- The extrusion vector, from the center of the bottom face to the center of the top face
    cairoScope $ do
        setColor black
        setLineWidth 1
        setDash [4, 4] 0
        sketch (Arrow (Line (Vec2 0 0) (isometric vec)) def)
        stroke

    setFontSize 12
    let legend x color legendText = cairoScope $ do
            setColor color
            setLineWidth 2
            moveTo x 125
            lineTo (x + 25) 125
            stroke
            setColor black
            moveTo (x + 32) 129
            showText legendText
    for_ (zip3 [-210, -95, 5] [mma 0, mma 1, mma 2] ["bottom face", "top face", "side walls"]) $
        \(x, color, legendText) -> legend x color legendText
    cairoScope $ do
        setColor black
        setLineWidth 1
        setDash [4, 4] 0
        moveTo 115 125
        lineTo 140 125
        stroke
        moveTo 147 129
        showText "vec"

test_loftVisual :: TestTree
test_loftVisual = testVisual "Loft between polygons" 420 360 "docs/geometry/threed/loft" $ \_ -> do
    let floors = [ hexagonAt 45 (deg 0) 0
                 , hexagonAt 30 (deg 30) 70
                 , hexagonAt 45 (deg 60) 140 ]
        centers = Vec3 0 0 <$> [0, 70, 140]
        Solid walls = loft floors

    setFontSize 14
    setColor black
    moveTo 10 30
    showText "loft [p0, p1, p2]"

    Cairo.translate 210 240

    for_ walls $ \wall -> cairoScope $ do
        setColor (withOpacity (mma 3) 0.9)
        setLineWidth 0.8
        sketch (isometric wall)
        stroke

    for_ (zip3 [mma 0, mma 1, mma 2] ["p0", "p1", "p2"] (zip floors centers)) $
        \(color, name, (floorPolygon, center)) -> do
            cairoScope $ do
                setColor color
                setLineWidth 2
                sketch (isometric floorPolygon)
                stroke
            cairoScope $ do
                setColor black
                moveToVec (isometric center +. Vec2 55 0)
                showText name



test_stlExport :: TestTree
test_stlExport = testGroup "STL export"
    [ test_triangulate3
    , test_writeSolidsSTL
    ]

test_triangulate3 :: TestTree
test_triangulate3 = testGroup "triangulate3"
    [ testCase "A square is triangulated into two triangles with correct normals" $ do
        let square = Polygon3 [ Vec3 0 0 0, Vec3 1 0 0, Vec3 1 1 0, Vec3 0 1 0 ]
            tris = triangulate3 square
        assertEqual "" (Expected 2) (Actual (length tris))
        assertEqual "" (Expected True) (Actual (all (\t -> _triNormal t == Vec3 0 0 1) tris))
    , testCase "An L-shape is triangulated into four triangles of correct total area" $ do
        let lShape = Polygon3 [ Vec3 0 0 0, Vec3 2 0 0, Vec3 2 1 0, Vec3 1 1 0, Vec3 1 2 0, Vec3 0 2 0 ]
            tris = triangulate3 lShape
        assertEqual "" (Expected 4) (Actual (length tris))
        assertApproxEqual "" (ExpectedWithin 1e-10 3) (Actual (sum (triangleArea <$> tris)))
    , testCase "A non-planar quad is triangulated into two triangles" $
        assertEqual "" (Expected 2) (Actual (length (triangulate3 (Polygon3 [ Vec3 0 0 0, Vec3 1 0 0, Vec3 1 1 0, Vec3 0 1 1 ]))))
    , testCase "Degenerate polygons are rejected" $ do
        assertEqual "" (Expected []) (Actual (triangulate3 (Polygon3 [ Vec3 0 0 0, Vec3 1 0 0 ])))
        assertEqual "" (Expected []) (Actual (triangulate3 (Polygon3 [ zero, zero, zero ])))
    , testProperty "Triangulating transformed hexagons" $
        forAll genTransformation3 $ \trafo ->
            let hexagon = transform3 trafo (regularHexagon 50)
                tris = triangulate3 hexagon
                normals = _triNormal <$> tris
                hexagonArea = 3 * sqrt 3 * 2500 / 2
                areaScale = norm (transformNormal3 trafo (Vec3 0 0 1))
            in  length tris === 4
                    .&&. all (\n -> norm n ~== 1) normals
                    .&&. all (\n -> n ~== head normals) normals
                    .&&. approxEqual (Tolerance 1e-5)
                            (sum (triangleArea <$> tris))
                            (areaScale * hexagonArea)
    ]

test_writeSolidsSTL :: TestTree
test_writeSolidsSTL = testCase "writeSolidsSTL stores each solid as a separate component" $ do
    let polygon = transform3 (rotateX (deg 25)) (regularHexagon 50)
        Solid faces = extrude (Vec3 0 0 10) polygon
        path = "/tmp/generative-art-writeSolidsSTL.stl"
    writeSolidsSTL path [Solid faces, Solid faces]
    contents <- readFile path
    let fileLines = lines contents
        componentLines = filter (isInfixOf "solid component_") fileLines
        facetCount = length (filter (isInfixOf "facet normal") fileLines)
        triangleCount = length (concatMap triangulate3 faces)
    assertEqual "" (Expected "solid model") (Actual (head fileLines))
    assertEqual "" (Expected "endsolid model") (Actual (last fileLines))
    assertEqual
        ""
        (Expected ["  solid component_0", "  endsolid component_0", "  solid component_1", "  endsolid component_1"])
        (Actual componentLines)
    assertEqual "" (Expected 20) (Actual triangleCount)
    assertEqual "" (Expected (2 * triangleCount)) (Actual facetCount)

test_objExport :: TestTree
test_objExport = testGroup "OBJ export"
    [ testCase "writeOBJ converts to the OBJ format's Y-up orientation" $ do
        writeOBJ "/tmp/generative-art-writeOBJ.obj" [Polygon3 [Vec3 1 2 3, Vec3 4 5 6]]
        contents <- readFile "/tmp/generative-art-writeOBJ.obj"
        assertEqual "" (Expected ["v 1.0 3.0 -2.0", "v 4.0 6.0 -5.0", "f 1 2"]) (Actual (lines contents))
    , testCase "writeOBJ stitches shared vertices" $ do
        writeOBJ
            "/tmp/generative-art-writeOBJ-stitched.obj"
            [ Polygon3 [Vec3 0 0 0, Vec3 1 0 0, Vec3 0 1 0]
            , Polygon3 [Vec3 1 0 0, Vec3 1 1 0, Vec3 0 1 0]
            ]
        contents <- readFile "/tmp/generative-art-writeOBJ-stitched.obj"
        assertEqual
            ""
            (Expected
                [ "v 0.0 0.0 0.0"
                , "v 1.0 0.0 0.0"
                , "v 0.0 0.0 -1.0"
                , "v 1.0 0.0 -1.0"
                , "f 1 2 3"
                , "f 2 4 3"
                ])
            (Actual (lines contents))
    , test_writeSolidsOBJ
    , test_writeSolidsOBJMultiple
    ]

test_writeSolidsOBJ :: TestTree
test_writeSolidsOBJ = testCase "writeSolidsOBJ serialises an extruded hexagon as n-gons" $ do
    let polygon = transform3 (rotateX (deg 25)) (regularHexagon 50)
        Solid faces = extrude (Vec3 0 0 10) polygon
        path = "/tmp/generative-art-writeSolidsOBJ.obj"
    writeSolidsOBJ path [Solid faces]
    contents <- readFile path
    let fileLines = lines contents
        objectLines = filter ("o " `isPrefixOf`) fileLines
        vertexLines = filter ("v " `isPrefixOf`) fileLines
        faceLines = filter ("f " `isPrefixOf`) fileLines
        faceCornerCounts = sort (length . tail . words <$> faceLines)
        allVertexIndices = concatMap (map read . tail . words) faceLines :: [Int]
    assertEqual "" (Expected ["o solid_0"]) (Actual objectLines)
    assertEqual "" (Expected 12) (Actual (length vertexLines))
    assertEqual "" (Expected 8) (Actual (length faceLines))
    assertEqual "" (Expected [4, 4, 4, 4, 4, 4, 6, 6]) (Actual faceCornerCounts)
    assertEqual "" (Expected (concatMap (replicate 3) [1 .. 12])) (Actual (sort allVertexIndices))

test_writeSolidsOBJMultiple :: TestTree
test_writeSolidsOBJMultiple = testCase "writeSolidsOBJ stores each solid as a separate object" $ do
    let polygon = transform3 (rotateX (deg 25)) (regularHexagon 50)
        Solid faces = extrude (Vec3 0 0 10) polygon
        path = "/tmp/generative-art-writeSolidsOBJ-multiple.obj"
    writeSolidsOBJ path [Solid faces, Solid faces]
    contents <- readFile path
    let fileLines = lines contents
        objectLines = filter ("o " `isPrefixOf`) fileLines
        faceLines = filter ("f " `isPrefixOf`) fileLines
        faceIndices = map (map read . tail . words) faceLines :: [[Int]]
    assertEqual "" (Expected ["o solid_0", "o solid_1"]) (Actual objectLines)
    -- OBJ vertex indices are file-wide, so the second object continues the
    -- vertex counter instead of restarting at 1.
    assertEqual "" (Expected (concatMap (replicate 3) [1 .. 12])) (Actual (sort (concat (take 8 faceIndices))))
    assertEqual "" (Expected (concatMap (replicate 3) [13 .. 24])) (Actual (sort (concat (drop 8 faceIndices))))

-- | Area of a triangle in 3D space.
triangleArea :: Triangle3 -> Double
triangleArea (Triangle3 _ (a, b, c)) = norm (crossProduct3 (b -. a) (c -. a)) / 2



genVec3 :: Gen Vec3
genVec3 = Vec3 <$> choose (-100, 100) <*> choose (-100, 100) <*> choose (-100, 100)

genNonZeroVec3 :: Gen Vec3
genNonZeroVec3 = suchThat genVec3 (/= zero)

genMat3 :: Gen Mat3
genMat3 = Mat3 <$> gen <*> gen <*> gen <*> gen <*> gen <*> gen <*> gen <*> gen <*> gen
  where
    gen = choose (-10, 10) :: Gen Double

genInvertibleMat3 :: Gen Mat3
genInvertibleMat3 = suchThat genMat3 (\m -> abs (det3 m) > 1e-3)

genTransformation3 :: Gen Transformation3
genTransformation3 = fmap mconcat $ sequence
    [ translate3 <$> genVec3
    , rotateX <$> arbitrary
    , rotateY <$> arbitrary
    , rotateZ <$> arbitrary
    , rotateAroundAxis <$> genVec3 <*> genNonZeroVec3 <*> arbitrary
    , scaleAround3' <$> genVec3 <*> genScale <*> genScale <*> genScale
    , mirrorAlongPlane <$> genVec3 <*> genNonZeroVec3
    , shear3 <$> genShear <*> genShear <*> genShear <*> genShear <*> genShear <*> genShear
    ]
  where
    genScale = choose (0.2, 5) :: Gen Double
    genShear = choose (-1, 1) :: Gen Double
