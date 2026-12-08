-- | Export of 3D geometry to mesh files.
--
-- This module complements "Draw": instead of rendering drawings as PNG or SVG,
-- it serialises 3D meshes ('Solid's, marching cubes surfaces, or dual
-- contouring quads) as ASCII STL files (triangles only), or as Wavefront OBJ
-- files (n-gon faces, in the format\'s conventional Y-up orientation), e.g.
-- for 3D printing, or mesh processing tools such as Blender.
module Draw.ThreeD (
      writeSTL
    , writeSolidSTL
    , writeOBJ
    , writeSolidOBJ
    ) where

import Data.Foldable (for_)
import Data.List (mapAccumL, sortOn)
import qualified Data.Map.Strict as Map
import System.IO

import Geometry.Algorithms.Triangulate (triangulate3)
import Geometry.Core
import Geometry.ThreeD (Solid (..))



-- | Serialise a list of connected components (as produced by
-- 'Geometry.Algorithms.Contour.isoSurfaces') to an ASCII STL file. The file is
-- structured as a top-level @solid model@ containing one nested
-- @solid component_N@ per component, so that downstream tools can either
-- treat the whole file as a single mesh or address individual components.
writeSTL
    :: FilePath
    -> [[Triangle3]] -- ^ List of triangles grouped by connected components
    -> IO ()
writeSTL filePath components = do
    h <- openFile filePath WriteMode
    hPutStrLn h "solid model"
    for_ (zip [0..] components) $ \(i, tris) -> do
        hPutStrLn h $ "  solid component_" ++ show i
        for_ tris $ \(Triangle3 (Vec3 nx ny nz) (Vec3 x0 y0 z0, Vec3 x1 y1 z1, Vec3 x2 y2 z2)) -> do
            hPutStrLn h $ "  facet normal " ++ show nx ++ " " ++ show ny ++ " " ++ show nz
            hPutStrLn h "    outer loop"
            hPutStrLn h $ "      vertex " ++ show x0 ++ " " ++ show y0 ++ " " ++ show z0
            hPutStrLn h $ "      vertex " ++ show x1 ++ " " ++ show y1 ++ " " ++ show z1
            hPutStrLn h $ "      vertex " ++ show x2 ++ " " ++ show y2 ++ " " ++ show z2
            hPutStrLn h "    endloop"
            hPutStrLn h "  endfacet"
        hPutStrLn h $ "  endsolid component_" ++ show i
    hPutStrLn h "endsolid model"
    hClose h

-- | Serialise a 'Solid' to an ASCII STL file. Each face of the solid is
-- triangulated with 'Geometry.Algorithms.Triangulate.triangulate3'; the solid
-- is written as a single connected component.
--
-- >>> import Geometry.ThreeD (extrude)
-- >>> :{
-- do
--   writeSolidSTL "/tmp/writeSolidSTL.stl" (extrude (Vec3 0 0 1) (Polygon3 [Vec3 0 0 0, Vec3 1 0 0, Vec3 0 1 0]))
--   contents <- readFile "/tmp/writeSolidSTL.stl"
--   print (length (lines contents))
-- :}
-- 60
writeSolidSTL
    :: FilePath
    -> Solid -- ^ Solid to export
    -> IO ()
writeSolidSTL filePath (Solid faces) = writeSTL filePath [concatMap triangulate3 faces]

-- | Serialise a list of polygons as a Wavefront OBJ file. Unlike 'writeSTL',
-- polygons are exported as n-gon faces (@f v1 v2 … vN@), preserving them
-- instead of triangulating; mesh editors such as Blender import them as-is.
--
-- Vertices are stitched together: positions shared between polygons are
-- written only once, and every face references the shared vertex, so the
-- result is a properly closed mesh rather than a bag of unrelated polygons.
-- Positions are compared exactly, which is fine because shared corners (e.g.
-- the cap and wall polygons of an extruded 'Solid') are computed identically.
--
-- OBJ files carry no up-axis metadata, and the de-facto convention of the
-- format is Y-up (Blender\'s importer, for one, treats OBJ as Y-up by
-- default). Since this library uses Z-up, 'writeOBJ' converts coordinates
-- accordingly (via 'zUpToYUp'), so with Blender\'s default import settings
-- the mesh appears exactly as in the library\'s coordinate system – matching
-- what 'writeSTL' produces for the same geometry.
--
-- Normals are not written since importers recompute them.
--
-- >>> :{
-- do
--   writeOBJ "/tmp/writeOBJ.obj" [Polygon3 [Vec3 0 0 0, Vec3 1 0 0, Vec3 0 1 0]]
--   contents <- readFile "/tmp/writeOBJ.obj"
--   mapM_ print (lines contents)
-- :}
-- "v 0.0 0.0 0.0"
-- "v 1.0 0.0 0.0"
-- "v 0.0 0.0 -1.0"
-- "f 1 2 3"
writeOBJ
    :: FilePath
    -> [Polygon3] -- ^ Polygons to export
    -> IO ()
writeOBJ filePath polygons = do
    h <- openFile filePath WriteMode
    let
        assignVertex (vertexMap, nextIndex) v = case Map.lookup v vertexMap of
            Just i -> ((vertexMap, nextIndex), i)
            Nothing -> ((Map.insert v nextIndex vertexMap, nextIndex + 1), nextIndex)
        ((indexMap, _), faceIndices) =
            mapAccumL (\state (Polygon3 corners) -> mapAccumL assignVertex state corners) (Map.empty, 1 :: Int) polygons
        vertices = (zUpToYUp . fst) <$> sortOn snd (Map.toList indexMap)
    for_ vertices $ \(Vec3 x y z) ->
        hPutStrLn h $ "v " ++ show x ++ " " ++ show y ++ " " ++ show z
    for_ faceIndices $ \indices ->
        hPutStrLn h $ "f " ++ unwords (show <$> indices)
    hClose h

-- | Map from the library\'s Z-up orientation to the Y-up orientation that is
-- the de-facto convention of the OBJ format.
zUpToYUp :: Vec3 -> Vec3
zUpToYUp (Vec3 x y z) = Vec3 x z (0 - y)

-- | Serialise a 'Solid' as a Wavefront OBJ file with one n-gon face per
-- polygon of the solid; see 'writeOBJ'.
--
-- >>> import Geometry.ThreeD (extrude)
-- >>> :{
-- do
--   writeSolidOBJ "/tmp/writeSolidOBJ.obj" (extrude (Vec3 0 0 1) (Polygon3 [Vec3 0 0 0, Vec3 1 0 0, Vec3 0 1 0]))
--   contents <- readFile "/tmp/writeSolidOBJ.obj"
--   print (length (lines contents))
-- :}
-- 11
writeSolidOBJ
    :: FilePath
    -> Solid -- ^ Solid to export
    -> IO ()
writeSolidOBJ filePath (Solid faces) = writeOBJ filePath faces
