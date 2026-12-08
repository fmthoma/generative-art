-- | STL export of 3D geometry.
--
-- This module complements "Draw": instead of rendering drawings as PNG or SVG,
-- it serialises 3D meshes ('Solid's, marching cubes surfaces, or dual
-- contouring quads) as ASCII STL files, e.g. for 3D printing or mesh
-- processing tools.
module Draw.ThreeD (
      writeSTL
    , writeQuadSTL
    , writeSolidSTL
    ) where

import Data.Foldable (for_)
import System.IO

import Geometry.Algorithms.Contour (Quad3, quadToTriangle3)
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

-- | Serialise a list of connected components (as produced by
-- 'Geometry.Algorithms.Contour.dualContour') to an ASCII STL file. Each
-- 'Geometry.Algorithms.Contour.Quad3' is emitted as two triangles. The file is
-- structured as a top-level @solid model@ containing one nested
-- @solid component_N@ per component, matching 'writeSTL'.
writeQuadSTL
    :: FilePath
    -> [[Quad3]] -- ^ List of quads grouped by connected components
    -> IO ()
writeQuadSTL filePath = writeSTL filePath . map (concatMap quadToTriangle3)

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
