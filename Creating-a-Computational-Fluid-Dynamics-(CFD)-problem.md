Many Computational Fluid Dynamics (CFD) problems examples exist in the [problems folder](https://github.com/MattH688/BERNAISE/tree/master/problems) from droplet generation (TBC), electrochemical manipulation (TBC) and [microfluidic simulations](https://github.com/MattH688/BERNAISE/blob/master/problems/flow_spiral.py). When creating a new problem, it is recommended you adapt one of the pre-existing problems available. 

A short list of problems are detailed here:
* [Spiral 2D microfluidic simulation](https://github.com/MattH688/BERNAISE/blob/master/problems/flow_spiral2D.py)
* [Spiral 3D microfluidic simulation](https://github.com/MattH688/BERNAISE/blob/master/problems/flow_spiral.py)
* [Microfluidic flow around cylinder with phase flow 2D](https://github.com/MattH688/BERNAISE/blob/master/problems/flow_around_cylinder_scaled.py)
* [Flow around cylinder with phase flow 2D](https://github.com/MattH688/BERNAISE/blob/master/problems/flow_around_cylinder.py)

## Setting up a CFD problem

All scripts must have `import dolfin as df` as this imports the [FEniCS](https://fenicsproject.org/) backend. The packages after are highly recommended but might differ between [problems](https://github.com/MattH688/BERNAISE/tree/master/problems). Most scripts begin with importing [numpy](https://numpy.org/), various [MPI related parallelisation functions](https://mpitutorial.com/tutorials/mpi-introduction/) and pre-defined conditions such as "Pressure" and "NoSlip".

```
import dolfin as df
import numpy as np
import os
from . import *
from common.io import mpi_is_root, load_mesh, mpi_barrier, mpi_comm, mpi_bcast, mpi_gather
from common.cmd import MPI_rank
# from mpi4py import MPI
from common.bcs import Fixed, Pressure, NoSlip
```

## Problem Functions

All problems have functions to initialise or change the problem over time. Depending on the problem, functions may need to be changed. The most important function is "[problem()](https://github.com/MattH688/BERNAISE/wiki/Creating-a-Computational-Fluid-Dynamics-(CFD)-problem#problem)" which defines parameters of the problem.

| Function | Description |
| --- | --- |
| [`problem()`](https://github.com/MattH688/BERNAISE/wiki/Creating-a-Computational-Fluid-Dynamics-(CFD)-problem#problem) | Creates dictionary of all problem parameters |
| [`mesh()`](https://github.com/MattH688/BERNAISE/wiki/Creating-a-Computational-Fluid-Dynamics-(CFD)-problem#mesh) | Creates or loads mesh |
| `initialize()` | Setting initial states/assumptions for EC/PF/NS |
| create_bcs() | Creating boundary conditions for the problem |
| `velocity_init()` | Defining velocity expression for the problem |
| tstep_hook() | Ran every time step of the problem |
| start_hook() | Ran at start of  the problem |
| [`FaceLength()`](https://github.com/MattH688/BERNAISE/wiki/Creating-a-Computational-Fluid-Dynamics-(CFD)-problem#facelength) | Calculates length and minimum of a defined subdomain|
| initial_phasefield() | Initial parameter of phase field |
| pf_mobility() | Manipulation of phase field |

### problem()

"problem()" is the most important function of the simulation as it setups and defines all parameters. Typically this is the only part of the code users will change and tailor to a desired problem.

A dictionary called "parameters" defined the CFD problem. The example is below from the problem [Spiral2D](https://github.com/MattH688/BERNAISE/blob/master/problems/flow_spiral2D.py).

```
    parameters = dict(
        solver="basic", # Type of problem solver
        folder="results_spiral2D", # Save folder
        import_mesh = True, # If importing XDMF mesh files
        scale_factor = scaling_factor, # Change mesh dimension (Use if mesh not in metres)
        mesh_file = "meshes/mesh_Spiral2D.xdmf", # Mesh filepath
        subdomains_file = "meshes/mf_Spiral2D.xdmf", # Subdomains filepath
        name_Facet = "inlet", # Name of inlet within "boundaries_Facet" for Hmin/H
        restart_folder=False, # Use if restarting from different folder
        enable_NS=True, # Enable Navier Stokes (NS)
        enable_PF=False, # Enable Phase Field (PF)
        enable_EC=False, # Enable Electrochem (EC)
        save_intv=5, # Export data time point interval
        stats_intv=5, # Export stats interval
        checkpoint_intv=50, # Export checkpoint for restart
        tstep=0, # Unsure
        dt=0.0015/factor, # s Time steps
        t_0=0., # s Start time
        T=8., # s Total time
        solutes=solutes, # I believe are electrochem (EC)/phase field (PF) related
        base_elements=base_elements, # Basic "CG"/"Lagrange" function space
        #
        H=0.41, # Length of inlet (Updated in "faceLength")
        Hmin=0, # Minimum of inlet (Updated in "faceLength")
        dim = 2, # Dimensions
        XInflow = True, # Direction of flow along X axis
        #
        # Simulation parameters
        grav_const=0.0, # 0 gravity as microfluidic
        inlet_velocity=-1.5, # m/s (Negative due to -x inflow direction)
        V_0=0., # Unsure
        #
        # Fluid parameters (Water at 22C)
        density=[998.2, 998.2], # Kg/m3
        viscosity=[1.003e-3, 1.003e-3], # Kg/m.s kinematic viscosity
        permittivity=[1., 1.], # EC?
        #
        # Solver parameters
        use_iterative_solvers=True, # if False, might have memory issues
        use_pressure_stabilization=False, # Seems to be a type of SUPG, unsure (see solver)
        #
        # Boundary related physical labels (Numbers within mf_subdomains.xdmf)
        #   Typically created within GMSH/Netgen and converted by Meshio
        boundaries_Facet = {'inlet': 10,
                            'outletL': 6,
                            'outletR': 3,
                            'wall': [2,4,5,7,8,9],
                            }
```

Some parameters such as `import_mesh` and `scale_factor` are problem specific. In this [example](https://github.com/MattH688/BERNAISE/blob/master/problems/flow_spiral2D.py), they relate to the "XDMF" import. Additional parameters can be found in other examples. It is best practise to adapt a pre-existing [problem](https://github.com/MattH688/BERNAISE/tree/master/problems) to avoid missing parameters important to enforce realistic physics.

Importing meshes in "XDMF" format requires the function [FaceLength()](https://github.com/MattH688/BERNAISE/wiki/Creating-a-Computational-Fluid-Dynamics-(CFD)-problem#facelength) available in [spiral2D](https://github.com/MattH688/BERNAISE/blob/master/problems/flow_spiral2D.py) and [spiral](https://github.com/MattH688/BERNAISE/blob/master/problems/flow_spiral.py) problems. Additionally `import_mesh` (confirming XDMF import), `scale_factor` (converting mesh to metres), `mesh_file` (location of mesh), `subdomains_file` (location of subdomains mesh), `name_Facet` (defining which subdomain to measure), `H`/`HZ` (boundary length) and `Hmin`/`HminZ` (boundary minimum). As mentioned in [CAD to 2D mesh](https://github.com/MattH688/BERNAISE/wiki/CAD-to-2D-mesh) and [CAD to 3D mesh](https://github.com/MattH688/BERNAISE/wiki/CAD-to-2D-mesh), we define the subdomain labels in the `boundaries_Facet` dictionary. It is important `name_Facet` corresponds to a string in the `boundaries_Facet` dictionary. Additionally [mesh()](https://github.com/MattH688/BERNAISE/wiki/Creating-a-Computational-Fluid-Dynamics-(CFD)-problem#mesh) is called within this function to automatically retrieve the `name_Facet` length and minimum of the face to fill `H`/`HZ` and `Hmin`/`HminZ`.

Using phase field may require definition of `contact_angle`, `etc` otherwise phase field might not realistically model real world physics. These parameters are explored further in the individual Navier-Stokes, phase flow and electrochemistry problem setups.

### mesh()

The mesh function has two versions, the FEniCS mesh generation using the Dolfin engine and the "XDMF" importing a mesh converted by [Meshio](https://github.com/nschloe/meshio). The difference is discussed in ["Why use a CAD mesh?"](https://github.com/MattH688/BERNAISE/wiki/Why-use-a-Computer-Aided-Design-(CAD)-mesh%3F) and explored further below.

**FEniCS mesh**

FEniCS has some pre-built meshes which can be used to to create rectangles and circles as well as adjusting mesh density. A full list of available meshes can be found in the [FEniCS demos](https://fenicsproject.org/docs/dolfin/1.4.0/python/demo/documented/built-in_meshes/python/documentation.html). The example below was from ["Flow around cylinder"](https://github.com/MattH688/BERNAISE/blob/master/problems/flow_around_cylinder.py) problem which demonstrates how individual meshes can be removed to make more complex meshes. Note the parameters used by `mesh()` function differ between examples but all parameters used by `mesh()` must be defined in [`problem() dictionary`](https://github.com/MattH688/BERNAISE/wiki/Creating-a-Computational-Fluid-Dynamics-(CFD)-problem#problem).

| Parameter | Description |
| --- | --- |
| `H` | Height of 2D rectangle |
| `L` | Length of 2D rectangle |
| `R` | Radius of 2D circle |
| `X0` | Position circle centre on X axis |
| `Y0` | Position circle centre on Y axis |
| `res` | Resolution of mesh |

```
def mesh(H, L, x0, y0, R, res, **namespace):
    # Create mesh
    channel = Rectangle(df.Point(0, 0), df.Point(L, H))
    cylinder = Circle(df.Point(x0, y0), R)
    domain = channel - cylinder
    mesh = generate_mesh(domain, res)
    return mesh
```
**"XDMF" mesh**

"XDMF" meshes have been converted from CAD designs using [Meshio](https://github.com/nschloe/meshio). More about [Why use a CAD design](https://github.com/MattH688/BERNAISE/wiki/Why-use-a-Computer-Aided-Design-(CAD)-mesh%3F) and converting [2D meshes](https://github.com/MattH688/BERNAISE/wiki/CAD-to-2D-mesh)/[3D meshes](https://github.com/MattH688/BERNAISE/wiki/CAD-to-3D-mesh) are available in the Wiki. The example below was from ["Flow around cylinder"](https://github.com/MattH688/BERNAISE/blob/master/problems/flow_spiral2D.py) which imports a 2D mesh and uses custom functions to define inflow direction. Note the parameters used by `mesh()` function differ between examples but all parameters used by `mesh()` must be defined in [`problem() dictionary`](https://github.com/MattH688/BERNAISE/wiki/Creating-a-Computational-Fluid-Dynamics-(CFD)-problem#problem).

| Parameter | Description |
| --- | --- |
| `mesh_file` | filepath to mesh file |
| `subdomains_file` | filepath to subdomains file |
| `XInflow` | Direction of inflow along X or Y axis |
| `boundaries_Facet` | Dictionary of boundaries names associated to physical labels |
| `name_Facet` | Name of the boundary to obtain minimum co-ordinates and length of boundary face |
| `scale_factor` | Factor to convert mesh to SI units (mm to m) |
| `import_mesh` | Variable to export boundary face details or mesh only |

```
def mesh(mesh_file, subdomains_file, XInflow,
            boundaries_Facet, name_Facet, scale_factor,
            import_mesh, **namespace):
```

 The `mesh()` function imports the "XDMF" mesh and uses `scale_factor` to adjust the mesh to SI units. Additionally, the mesh is moved to the origin along all axes to avoid issues with negative minimums used to calculate [`velocity_init()`](https://github.com/MattH688/BERNAISE/wiki/Creating-a-Computational-Fluid-Dynamics-(CFD)-problem#velocity_init). 

```
    # Load mesh from file (NETGEN mesh as .grid to .xml using DOLFIN)
    
    mesh = df.Mesh()
    with df.XDMFFile(mpi_comm(),mesh_file) as infile:
        infile.read(mesh)

    # # Scale mesh from mm to m
    x = mesh.coordinates()
    x[:, :] *= scale_factor
    # # Move mesh so co-ords always positive
    #
    xymin = x.min(axis=0) 
    mpi_barrier()
    xymin = np.min(mpi_gather(xymin, 0))
    mpi_barrier()
    xymin = mpi_bcast(xymin, 0)
    mpi_barrier()

    x[:, :] = x[:, :] - xymin
    # Apply to mesh
    mesh.bounding_box_tree().build(mesh) 

    # Define boundary conditions
    dim = mesh.topology().dim()
    if mpi_is_root():   
        print('Dim:',dim)

    # Ensure all processes have completed
    mpi_barrier()
```

The `mesh()` import has two exports using the variable `import_mesh`. If `import_mesh` is true, only the "mesh" is returned and if false, "mesh" and "parameters" important for [assigning `H` and `Hmin`](https://github.com/MattH688/BERNAISE/wiki/Creating-a-Computational-Fluid-Dynamics-(CFD)-problem#problem). The parameters for `H` and `Hmin` are obtained using the [`FaceLength()`](https://github.com/MattH688/BERNAISE/wiki/Creating-a-Computational-Fluid-Dynamics-(CFD)-problem#facelength) function which exports both X and Y length and minimum of a defined boundary face.

```
    if import_mesh: #Mesh import only if true
        return mesh
    else: #Otherwise generating length and min of boundary facet assuming line

        # Retrieve length and min of boundary facet (inlet in most cases)
        [X, Y, Xmin, Ymin] = FaceLength(boundaries_Facet[name_Facet], mesh,
            subdomains_file, dim)

        # Save length/min to dictionary
        #   This will not overwrite prior dictionary
        #    as this is in an independent function
        parameters = dict()
        parameters["dim"] = dim
        if XInflow == True:
            parameters["H"] = Y
            parameters["Hmin"] = Ymin
        else:
            parameters["H"] = X
            parameters["Hmin"] = Xmin

        # Ensure all processes have completed (Might be redundant)
        mpi_barrier()

        return mesh, parameters
```

### FaceLength()

### velocity_init()