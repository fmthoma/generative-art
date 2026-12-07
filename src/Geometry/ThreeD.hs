-- | 3D transformations. This module is the three-dimensional counterpart to the
-- 2D transformations of "Geometry.Core"; shapes live in @'Vec3'@ space, and are
-- moved around with 'Transform3'\/'Transformation3' instead of
-- 'Transform'\/'Transformation'.
module Geometry.ThreeD
    ( Solid(..)
    , extrude
    , loft
    , Mat3(..)
    , det3
    , mulMV3
    , mulVTM3
    , Transform3(..)
    , Transformation3(..)
    , transformNormal3
    , translate3
    , rotateX
    , rotateY
    , rotateZ
    , rotateAroundAxis
    , scale3
    , scale3'
    , scaleAround3
    , scaleAround3'
    , mirrorAlongPlane
    , mirrorXCoords3
    , mirrorYCoords3
    , mirrorZCoords3
    , shear3
    ) where

import           Control.DeepSeq
import           Data.Bifunctor      (bimap)
import           Data.List           (zipWith4)
import qualified Data.Map            as M
import qualified Data.Set            as S
import           Data.Vector         (Vector)

import           Geometry.Core



-- | \(3\times3\) matrix.
data Mat3 = Mat3 !Double !Double !Double !Double !Double !Double !Double !Double !Double
    -- ^ @'Mat3' a11 a12 a13 a21 a22 a23 a31 a32 a33@ \(= \begin{pmatrix}a_{11} & a_{12} & a_{13}\\ a_{21} & a_{22} & a_{23}\\ a_{31} & a_{32} & a_{33}\end{pmatrix}\)
    deriving (Eq, Ord, Show)

-- | Determinant of a \(3\times3\) matrix.
--
-- >>> det3 (Mat3 1 2 3 4 5 6 7 8 10)
-- -3.0
det3 :: Mat3 -> Double
det3 (Mat3 a11 a12 a13 a21 a22 a23 a31 a32 a33) =
    a11 * (a22*a33 - a23*a32)
  - a12 * (a21*a33 - a23*a31)
  + a13 * (a21*a32 - a22*a31)

-- | Multiply a matrix \(A\) with a (column) vector \(\mathbf b\).
--
-- \[
-- \begin{pmatrix}c_1\\c_2\\c_3\end{pmatrix}
-- = \begin{pmatrix}a_{11}&a_{12}&a_{13}\\ a_{21}&a_{22}&a_{23}\\ a_{31}&a_{32}&a_{33}\end{pmatrix}
--       \begin{pmatrix}b_1\\ b_2\\ b_3\end{pmatrix}
-- = \begin{pmatrix}
--       a_{11}b_1+a_{12}b_2+a_{13}b_3 \\
--       a_{21}b_1+a_{22}b_2+a_{23}b_3 \\
--       a_{31}b_1+a_{32}b_2+a_{33}b_3
--   \end{pmatrix}
-- \]
--
-- >>> mulMV3 (Mat3 1 2 3 4 5 6 7 8 10) (Vec3 1 1 1)
-- Vec3 6.0 15.0 25.0
mulMV3 :: Mat3 -> Vec3 -> Vec3
mulMV3 (Mat3 a11 a12 a13 a21 a22 a23 a31 a32 a33) (Vec3 b1 b2 b3) =
    Vec3 (a11*b1 + a12*b2 + a13*b3)
         (a21*b1 + a22*b2 + a23*b3)
         (a31*b1 + a32*b2 + a33*b3)

-- | Multiply a (row) vector \(\mathbf a^\top\) with a matrix \(A\).
--
-- \[
-- \begin{pmatrix}c_1&c_2&c_3\end{pmatrix}
-- = \begin{pmatrix}b_1&b_2&b_3\end{pmatrix}
--       \begin{pmatrix}a_{11}&a_{12}&a_{13}\\ a_{21}&a_{22}&a_{23}\\ a_{31}&a_{32}&a_{33}\end{pmatrix}
-- = \begin{pmatrix}
--       b_1a_{11}+b_2a_{21}+b_3a_{31} &
--       b_1a_{12}+b_2a_{22}+b_3a_{32} &
--       b_1a_{13}+b_2a_{23}+b_3a_{33}
--   \end{pmatrix}
-- \]
mulVTM3 :: Vec3 -> Mat3 -> Vec3
mulVTM3 (Vec3 b1 b2 b3) (Mat3 a11 a12 a13 a21 a22 a23 a31 a32 a33) =
    Vec3 (b1*a11 + b2*a21 + b3*a31)
         (b1*a12 + b2*a22 + b3*a32)
         (b1*a13 + b2*a23 + b3*a33)

-- | Multiplicative semigroup.
instance Semigroup Mat3 where
    Mat3   a11 a12 a13
           a21 a22 a23
           a31 a32 a33
      <>
      Mat3 b11 b12 b13
           b21 b22 b23
           b31 b32 b33

      = Mat3 (a11*b11 + a12*b21 + a13*b31) (a11*b12 + a12*b22 + a13*b32) (a11*b13 + a12*b23 + a13*b33)
             (a21*b11 + a22*b21 + a23*b31) (a21*b12 + a22*b22 + a23*b32) (a21*b13 + a22*b23 + a23*b33)
             (a31*b11 + a32*b21 + a33*b31) (a31*b12 + a32*b22 + a33*b32) (a31*b13 + a32*b23 + a33*b33)

-- | Multiplicative monoid.
instance Monoid Mat3 where
    mempty = Mat3 1 0 0
                   0 1 0
                   0 0 1

-- | Multiplicative group.
instance Group Mat3 where
    inverse m@(Mat3 a11 a12 a13 a21 a22 a23 a31 a32 a33)
        = let x = 1 / det3 m
        in  Mat3 (x*(a22*a33 - a23*a32)) (x*(a13*a32 - a12*a33)) (x*(a12*a23 - a13*a22))
                 (x*(a23*a31 - a21*a33)) (x*(a11*a33 - a13*a31)) (x*(a13*a21 - a11*a23))
                 (x*(a21*a32 - a22*a31)) (x*(a12*a31 - a11*a32)) (x*(a11*a22 - a12*a21))

instance VectorSpace Mat3 where
    Mat3 a11 a12 a13 a21 a22 a23 a31 a32 a33 +. Mat3 b11 b12 b13 b21 b22 b23 b31 b32 b33 =
        Mat3 (a11+b11) (a12+b12) (a13+b13) (a21+b21) (a22+b22) (a23+b23) (a31+b31) (a32+b32) (a33+b33)
    Mat3 a11 a12 a13 a21 a22 a23 a31 a32 a33 -. Mat3 b11 b12 b13 b21 b22 b23 b31 b32 b33 =
        Mat3 (a11-b11) (a12-b12) (a13-b13) (a21-b21) (a22-b22) (a23-b23) (a31-b31) (a32-b32) (a33-b33)
    s *. Mat3 a11 a12 a13 a21 a22 a23 a31 a32 a33 =
        Mat3 (s*a11) (s*a12) (s*a13) (s*a21) (s*a22) (s*a23) (s*a31) (s*a32) (s*a33)
    zero = Mat3 0 0 0 0 0 0 0 0 0

instance NFData Mat3 where rnf _ = ()

-- | Affine transformation. Typically these are not written using the constructor
-- directly, but by combining functions such as 'translate3' or 'rotateAroundAxis'
-- using '<>'.
--
-- \[
-- \begin{pmatrix}\mathbf{x'}\\1\end{pmatrix}
-- = \begin{pmatrix} A \mathbf x + \mathbf b\\1\end{pmatrix}
-- = \left(\begin{array}{ccc|c} a_{11} & a_{12} & a_{13} & b_1 \\ a_{21} & a_{22} & a_{23} & b_2 \\ a_{31} & a_{32} & a_{33} & b_3 \\ \hline 0 & 0 & 0 & 1\end{array}\right)
--   \begin{pmatrix}\mathbf x\\ 1\end{pmatrix}
-- \]
data Transformation3 = Transformation3 !Mat3 !Vec3
    deriving (Eq, Ord, Show)

instance NFData Transformation3 where rnf _ = ()

-- | The order transformations are applied in function order:
--
-- @
-- 'transform3' ('scale3' s <> 'translate3' p)
-- ==
-- 'transform3' ('scale3' s) . 'transform3' ('translate3' p)
-- @
--
-- In other words, this first translates its argument, and then scales.
instance Semigroup Transformation3 where
    Transformation3 m1 v1 <> Transformation3 m2 v2 = Transformation3 (m1 <> m2) (m1 `mulMV3` v2 +. v1)

instance Monoid Transformation3 where
    mempty = Transformation3 mempty zero

instance Group Transformation3 where
    inverse (Transformation3 m v) = Transformation3 m' (negateV (m' `mulMV3` v))
      where
        m' = inverse m

-- | Transform geometry using an affine transformation.
--
-- This allows for a multitude of common transformations, such as translation
-- ('translate3'), rotation ('rotateX', 'rotateY', 'rotateZ', 'rotateAroundAxis')
-- or scaling ('scale3').
--
-- Simple transformations can be combined to yield more complex operations, such as
-- rotating around an axis, which can be achieved by moving a point on the axis
-- to the origin, rotating, and then moving back:
--
-- @
-- 'rotateAroundAxis' support direction angle
-- == 'translate3' support <> 'rotateAroundAxis' zero direction angle <> 'inverse' ('translate3' support)
-- @
class Transform3 geo where
    transform3 :: Transformation3 -> geo -> geo

-- | Transform the result of a function.
instance Transform3 b => Transform3 (a -> b) where
    transform3 t f = transform3 t . f

instance Transform3 Vec3 where
    transform3 (Transformation3 (Mat3 a11 a12 a13 a21 a22 a23 a31 a32 a33) (Vec3 b1 b2 b3))
               (Vec3 x y z)
        = Vec3 (a11*x + a12*y + a13*z + b1)
               (a21*x + a22*y + a23*z + b2)
               (a31*x + a32*y + a33*z + b3)

-- | Vertices are transformed as points, the normal is transformed as a normal
-- (see 'transformNormal3') and renormalized to unit length.
instance Transform3 Triangle3 where
    transform3 t (Triangle3 n vs) = Triangle3 (normalize3 (transformNormal3 t n)) (transform3 t vs)

instance Transform3 Polygon3 where
    transform3 t (Polygon3 ps) = Polygon3 (transform3 t ps)

instance Transform3 Solid where
    transform3 t (Solid ps) = Solid (transform3 t ps)

instance Transform3 Transformation3 where
    transform3 = (<>)

-- | Points mapped to the same point will unify to a single entry
instance (Ord a, Transform3 a) => Transform3 (S.Set a) where
    transform3 t = S.map (transform3 t)

instance Transform3 a => Transform3 (M.Map k a) where
    transform3 t = fmap (transform3 t)

instance Transform3 a => Transform3 [a] where
    transform3 t = fmap (transform3 t)

instance Transform3 a => Transform3 (Vector a) where
    transform3 t = fmap (transform3 t)

instance (Transform3 a, Transform3 b) => Transform3 (Either a b) where
    transform3 t = bimap (transform3 t) (transform3 t)

instance (Transform3 a, Transform3 b) => Transform3 (a,b) where
    transform3 t (a,b) = (transform3 t a, transform3 t b)

instance (Transform3 a, Transform3 b, Transform3 c) => Transform3 (a,b,c) where
    transform3 t (a,b,c) = (transform3 t a, transform3 t b, transform3 t c)

instance (Transform3 a, Transform3 b, Transform3 c, Transform3 d) => Transform3 (a,b,c,d) where
    transform3 t (a,b,c,d) = (transform3 t a, transform3 t b, transform3 t c, transform3 t d)

instance (Transform3 a, Transform3 b, Transform3 c, Transform3 d, Transform3 e) => Transform3 (a,b,c,d,e) where
    transform3 t (a,b,c,d,e) = (transform3 t a, transform3 t b, transform3 t c, transform3 t d, transform3 t e)

-- | Don’t transform the contents.
instance Transform3 (NoTransform a) where
    transform3 _ x = x

-- | Transform a normal of a plane (e.g. the 'Triangle3' normal). Normals cannot be
-- transformed like points; instead, they transform with the inverse-transpose of
-- the linear part (up to a factor):
--
-- \[
-- \mathbf n' = \det(A) \, \mathbf n^\top A^{-1}
-- \]
--
-- This preserves perpendicularity under non-uniform scaling, and flips the normal
-- if the transformation changes orientation (e.g. mirroring).
transformNormal3 :: Transformation3 -> Vec3 -> Vec3
transformNormal3 (Transformation3 m _) n = det3 m *. mulVTM3 n (inverse m)

normalize3 :: Vec3 -> Vec3
normalize3 v = let l = norm v in if l == 0 then v else v /. l

-- | Translate the argument by an offset given by the vector. @'translate3' ('Vec3' 0 0 0) = 'mempty'@.
--
-- \[
-- \text{translate}\begin{pmatrix}\Delta_x\\\Delta_y\\\Delta_z\end{pmatrix}
--     = \left(\begin{array}{ccc|c} 1 & 0 & 0 & \Delta_x \\ 0 & 1 & 0 & \Delta_y \\ 0 & 0 & 1 & \Delta_z \\ \hline 0 & 0 & 0 & 1\end{array}\right)
-- \]
--
-- This effectively adds the 'Vec3' to all contained 'Vec3's in the target.
--
-- >>> transform3 (translate3 (Vec3 1 2 3)) (Vec3 10 20 30)
-- Vec3 11.0 22.0 33.0
translate3 :: Vec3 -> Transformation3
translate3 = Transformation3 mempty

-- | Rotate around the X axis in mathematically positive direction (right-handed).
-- @'rotateX' ('rad' 0) = 'mempty'@.
--
-- \[
-- \text{rotateX}(\alpha) = \left(\begin{array}{ccc|c} 1 & 0 & 0 & 0 \\ 0 & \cos(\alpha) & -\sin(\alpha) & 0 \\ 0 & \sin(\alpha) & \cos(\alpha) & 0 \\ \hline 0 & 0 & 0 & 1\end{array}\right)
-- \]
rotateX :: Angle -> Transformation3
rotateX alpha = Transformation3 m zero
  where
    a = getRad alpha
    m = Mat3 1 0 0
             0 (cos a) (-sin a)
             0 (sin a) ( cos a)

-- | Rotate around the Y axis in mathematically positive direction (right-handed).
-- @'rotateY' ('rad' 0) = 'mempty'@.
--
-- \[
-- \text{rotateY}(\alpha) = \left(\begin{array}{ccc|c} \cos(\alpha) & 0 & \sin(\alpha) & 0 \\ 0 & 1 & 0 & 0 \\ -\sin(\alpha) & 0 & \cos(\alpha) & 0 \\ \hline 0 & 0 & 0 & 1\end{array}\right)
-- \]
rotateY :: Angle -> Transformation3
rotateY alpha = Transformation3 m zero
  where
    a = getRad alpha
    m = Mat3 (cos a) 0 (sin a)
             0 1 0
             (-sin a) 0 ( cos a)

-- | Rotate around the Z axis in mathematically positive direction (right-handed).
-- This is the 3D generalization of the 2D 'rotate'. @'rotateZ' ('rad' 0) = 'mempty'@.
--
-- \[
-- \text{rotateZ}(\alpha) = \left(\begin{array}{ccc|c} \cos(\alpha) & -\sin(\alpha) & 0 & 0 \\ \sin(\alpha) & \cos(\alpha) & 0 & 0 \\ 0 & 0 & 1 & 0 \\ \hline 0 & 0 & 0 & 1\end{array}\right)
-- \]
rotateZ :: Angle -> Transformation3
rotateZ alpha = Transformation3 m zero
  where
    a = getRad alpha
    m = Mat3 (cos a) (-sin a) 0
             (sin a) ( cos a) 0
             0 0 1

-- | Rotate around an axis given by a support point and a direction.
-- The direction need not be normalized (but must not be zero).
-- For the coordinate axes, use 'rotateX', 'rotateY' or 'rotateZ'.
--
-- \[
-- \text{rotateAroundAxis}(\mathbf p, \mathbf k, \alpha)
--     = \left(\begin{array}{ccc|c}
--       t k_x^2 + c & t k_x k_y - s k_z & t k_x k_z + s k_y \\
--       t k_x k_y + s k_z & t k_y^2 + c & t k_y k_z - s k_x &
--       \multirow{3}{*}{\(A \mathbf p + \mathbf b - \mathbf p\)} \\
--       t k_x k_z - s k_y & t k_y k_z + s k_x & t k_z^2 + c \\ \hline
--       0 & 0 & 0 & 1
--     \end{array}\right)
-- \quad\text{where } \mathbf k = \frac{\mathbf{direction}}{|\mathbf{direction}|},
-- \ c = \cos(\alpha),\ s = \sin(\alpha),\ t = 1 - c
-- \]
rotateAroundAxis :: Vec3 -> Vec3 -> Angle -> Transformation3
rotateAroundAxis support direction angle = translate3 support <> rotateAroundAxisAtOrigin direction angle <> inverse (translate3 support)

rotateAroundAxisAtOrigin :: Vec3 -> Angle -> Transformation3
rotateAroundAxisAtOrigin direction alpha = Transformation3 m zero
  where
    Vec3 kx ky kz = normalize3 direction
    a = getRad alpha
    c = cos a
    s = sin a
    t = 1 - c
    m = Mat3 (t*kx*kx + c)    (t*kx*ky - s*kz) (t*kx*kz + s*ky)
             (t*kx*ky + s*kz) (t*ky*ky + c)    (t*ky*kz - s*kx)
             (t*kx*kz - s*ky) (t*ky*kz + s*kx) (t*kz*kz + c)

-- | Scale the geometry relative to zero, maintaining aspect ratio.
--
-- >>> transform3 (scale3 2) (Vec3 1 2 3)
-- Vec3 2.0 4.0 6.0
scale3 :: Double -> Transformation3
scale3 x = scale3' x x x

-- | Scale the geometry with adjustable aspect ratio. @'scale3'' 1 1 1 = 'mempty'@.
--
-- \[
-- \text{scale3'}(s_x,s_y,s_z) = \left(\begin{array}{ccc|c} s_x & 0 & 0 & 0 \\ 0 & s_y & 0 & 0 \\ 0 & 0 & s_z & 0 \\ \hline 0 & 0 & 0 & 1\end{array}\right)
-- \]
--
-- While being more general and mathematically more natural than 'scale3', this
-- function is used less in practice, hence it gets the prime in the name.
--
-- >>> transform3 (scale3' 2 3 4) (Vec3 1 1 1)
-- Vec3 2.0 3.0 4.0
scale3' :: Double -> Double -> Double -> Transformation3
scale3' x y z = Transformation3 m zero
  where
    m = Mat3 x 0 0
             0 y 0
             0 0 z

-- | Scale the geometry relative to a point, maintaining aspect ratio.
scaleAround3 :: Vec3 -> Double -> Transformation3
scaleAround3 pivot x = translate3 pivot <> scale3 x <> inverse (translate3 pivot)

-- | Scale the geometry relative to a point, with adjustable aspect ratio.
--
-- While being more general and mathematically more natural than this function,
-- 'scaleAround3' is used less in practice, hence it gets the prime in the name.
scaleAround3' :: Vec3 -> Double -> Double -> Double -> Transformation3
scaleAround3' pivot x y z = translate3 pivot <> scale3' x y z <> inverse (translate3 pivot)

-- | Mirror the geometry along a plane, given by a support point and a normal.
-- The normal need not be normalized (but must not be zero).
--
-- This function is called 'mirrorAlongPlane' and not @mirror3@ since the latter
-- would not convey that it mirrors along a plane, not a point.
--
-- >>> transform3 (mirrorAlongPlane zero (Vec3 0 0 1)) (Vec3 1 2 3)
-- Vec3 1.0 2.0 (-3.0)
mirrorAlongPlane :: Vec3 -> Vec3 -> Transformation3
mirrorAlongPlane support normal = Transformation3 m v
  where
    nHat = normalize3 normal
    Vec3 nx ny nz = nHat
    m = Mat3 (1 - 2*nx*nx) (0 - 2*nx*ny) (0 - 2*nx*nz)
             (0 - 2*ny*nx) (1 - 2*ny*ny) (0 - 2*ny*nz)
             (0 - 2*nz*nx) (0 - 2*nz*ny) (1 - 2*nz*nz)
    v = (2 * (support `dotProduct` nHat)) *. nHat

-- | Invert all X coordinates.
--
-- NB: if it was called @mirrorX3@ it wouldn’t be clear whether it mirrors the X
-- coordinates, or along the X axis, which would mirror the Y and Z coordinates.
-- The longer name makes it clearer.
--
-- >>> transform3 mirrorXCoords3 (Vec3 1 2 3)
-- Vec3 (-1.0) 2.0 3.0
mirrorXCoords3 :: Transformation3
mirrorXCoords3 = scale3' (-1) 1 1

-- | Invert all Y coordinates.
mirrorYCoords3 :: Transformation3
mirrorYCoords3 = scale3' 1 (-1) 1

-- | Invert all Z coordinates.
mirrorZCoords3 :: Transformation3
mirrorZCoords3 = scale3' 1 1 (-1)

-- | Shear with a factor along all axes relative to zero.
-- @'shear3' 0 0 0 0 0 0 = 'mempty'@.
--
-- \[
-- \text{shear3}(s_{xy}, s_{xz}, s_{yx}, s_{yz}, s_{zx}, s_{zy})
--     = \left(\begin{array}{ccc|c} 1 & s_{xy} & s_{xz} & 0 \\ s_{yx} & 1 & s_{yz} & 0 \\ s_{zx} & s_{zy} & 1 & 0 \\ \hline 0 & 0 & 0 & 1\end{array}\right)
-- \]
shear3
    :: Double -- ^ Shear of \(y\) into the \(x\) direction, \(s_{xy}\).
    -> Double -- ^ Shear of \(z\) into the \(x\) direction, \(s_{xz}\).
    -> Double -- ^ Shear of \(x\) into the \(y\) direction, \(s_{yx}\).
    -> Double -- ^ Shear of \(z\) into the \(y\) direction, \(s_{yz}\).
    -> Double -- ^ Shear of \(x\) into the \(z\) direction, \(s_{zx}\).
    -> Double -- ^ Shear of \(y\) into the \(z\) direction, \(s_{zy}\).
    -> Transformation3
shear3 sxy sxz syx syz szx szy = Transformation3 m zero
  where
    m = Mat3 1 sxy sxz
             syx 1 syz
             szx szy 1



-- | A solid, i.e. a collection of polygons in 3D space.
newtype Solid = Solid [Polygon3]

instance NFData Solid where rnf (Solid ps) = rnf ps

-- | Extrude a polygon along a vector. The resulting solid is bounded by the
-- polygon itself, a copy of it translated by the vector, and a side wall
-- spanning each edge of the polygon and its translated counterpart.
--
-- >>> let Solid faces = extrude (Vec3 0 0 1) (Polygon3 [Vec3 0 0 0, Vec3 1 0 0, Vec3 0 1 0])
-- >>> length faces
-- 5
extrude :: Vec3 -> Polygon3 -> Solid
extrude vec pol = Solid (pol : top : connectPolygons pol top)
  where
    top = transform3 (translate3 vec) pol

-- | Loft between polygons: consecutive polygons are connected with side
-- walls, one wall per pair of corresponding edges. Only the walls become
-- part of the solid; in particular, the first and last polygon are not
-- closed off.
--
-- All input polygons are expected to have the same number of vertices,
-- and to be aligned so that edges are drawn from the n-th vertex of one
-- polygon to the n-th vertex of the next.
--
-- >>> :{
-- let Solid faces = loft [ Polygon3 [Vec3 0 0 0, Vec3 1 0 0, Vec3 0 1 0]
--                       , Polygon3 [Vec3 0 0 1, Vec3 1 0 1, Vec3 0 1 1] ]
-- :}
--
-- >>> length faces
-- 3
loft :: [Polygon3] -> Solid
loft polys = Solid (concat (uncurry connectPolygons <$> zip polys (drop 1 polys)))

-- | Side walls connecting two polygons: for each edge of the first polygon,
-- a wall spanning it and the corresponding edge of the second polygon.
connectPolygons :: Polygon3 -> Polygon3 -> [Polygon3]
connectPolygons (Polygon3 ps) (Polygon3 qs) =
    zipWith4 wall ps (successors ps) (successors qs) qs
  where
    wall p p' q' q = Polygon3 [p, p', q', q]
    successors xs = drop 1 xs ++ take 1 xs
