Once a design has been created in a CAD package, it should be exported as "STEP" file. From experimenting, "STEP" files appear to have a higher success rate compared to "STL" files. This is likely due to how "STL" files differ from "STEP" files. [GMSH](https://gmsh.info/) or [Netgen](https://ngsolve.org/) can be used to create 3D meshes with surface labels. For [GMSH](https://gmsh.info/), a guide is available in [CAD to 2D mesh](https://github.com/MattH688/BERNAISE/wiki/CAD-to-2D-mesh#gmsh-step-to-msh-mesh-generation) and return to [Meshio "MSH" to 3D "XDMF" conversion](https://github.com/MattH688/BERNAISE/wiki/CAD-to-3D-mesh#meshio-msh-to-3d-xdmf-conversion). [Netgen](https://ngsolve.org/) is an  mesh generation and will pre-label all boundaries in a "MSH" mesh file unlike [GMSH](https://gmsh.info/) which requires pre-defined physical labels.

## Netgen STEP to MSH mesh generation

Once exported as an "STEP", the file can be imported in [Netgen](https://ngsolve.org/). Once in [Netgen](https://ngsolve.org/), mesh setting can be defined in the "mesh" tab. Minimum and maximum mesh density can be set with the ability to define points of increased density.

_Insert mesh settings annotated_

_Insert points of increased density_

## Meshio "MSH" to 2D "XDMF" conversion

Once [GMSH](https://gmsh.info/) or [Netgen](https://ngsolve.org/) has generated a "MSH", the file needs to be converted to "XDMF" for [FEniCS](https://fenicsproject.org/) import using [Meshio](https://github.com/nschloe/meshio). "XDMF" is used due to the performance comparison compared to other mesh file formats (see [Meshio](https://github.com/nschloe/meshio) performance comparison table below).

![Comparison of mesh file types from Meshio](https://camo.githubusercontent.com/942c1bd5ba4a6525fb7ce40f482851ae47c80b1e/68747470733a2f2f6e7363686c6f652e6769746875622e696f2f6d657368696f2f66696c6573697a65732e737667)

For 3D conversion, there is a [importScript.py](https://github.com/MattH688/BERNAISE/blob/master/meshes/importScript.py) available. The file will automated the conversion from "MSH" to "XDMF" using [Meshio](https://github.com/nschloe/meshio). 

The first line of the code imports the "MSH" file we created in either [GMSH](https://gmsh.info/) or [Netgen](https://ngsolve.org/). In this example, the filename was `Spiral3D02.msh`.

`msh = meshio.read("Spiral3D02.msh")`

The next line exports the mesh in "XDMF" format. In this example, the exported file is labelled `mesh_Spiral3D.xdmf` which can be changed. This extract the 3D volume in `tetra`, short for tetrahedral cells.

`meshio.write("mesh_Spiral3D.xdmf", meshio.Mesh(points=msh.points, cells={"tetra": msh.cells["tetra"]}))`

The next part of the code extracts the physical triangle labels important for defining the subdomains boundaries. The `triangle` cells signifies 3D surface boundaries. The file is labelled `mf_Spiral3D.xdmf`.

`meshio.write("mf_Spiral3D.xdmf", meshio.Mesh(points=msh.points, cells={"triangle": msh.cells["triangle"]}, cell_data={"triangle": {"name_to_read": msh.cell_data["triangle"]["gmsh:physical"]}}))`

The final, optional part tests the physical labelling. The code uses the dolfin package, `from dolfin import *`, to import the "XDMF" file mesh and subdomains. Through importing both meshes, `It_facet = SubsetIterator(mf,14)` can be used to find all physical labels which are labelled "14".

```
from dolfin import *
mesh = Mesh()
with XDMFFile("mesh_Spiral3D.xdmf") as infile:
    infile.read(mesh)
mvc = MeshValueCollection("size_t", mesh, 2)
with XDMFFile("mf_Spiral3D.xdmf") as infile:
    infile.read(mvc, "name_to_read")
mf = cpp.mesh.MeshFunctionSizet(mesh, mvc)
It_facet = SubsetIterator(mf,14)
```