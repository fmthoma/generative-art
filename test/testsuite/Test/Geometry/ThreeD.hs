module Test.Geometry.ThreeD (tests) where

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
        choose (-10, 10) $ \distance ->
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
