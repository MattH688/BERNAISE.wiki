Adding Phase Flow (PF) to a Navier-Stokes (NS) problem is relatively simple assuming [Creating a CFD problem](https://github.com/MattH688/BERNAISE/wiki/Creating-a-Computational-Fluid-Dynamics-(CFD)-problem) has been followed and support from PF examples such as [flow focusing (NS/PF)](https://github.com/MattH688/BERNAISE/blob/master/problems/flow_focusing.py) and [flow around a cylinder (NS/PF)](https://github.com/MattH688/BERNAISE/blob/master/problems/flow_around_cylinder_scaled.py).

<!--
Phase flow is 
-->
The difficulties with using PF come when implementing the constants `interface_thickness`, `surface_tension` and `pf_mobility_coeff`. All 3 of the parameters need to be controlled to produce realistic PF conditions. Often `surface_tension` is retrieved from the literature and `interface_thickness` is around half the element size of the mesh. `surface_tension` controls how flexible the interface between the fluids. The interface_thickness controls the size of the scale, -1 and +1, between the two fluids. The remaining parameter, `pf_mobility_coeff`, acts a as stabilisation coefficient to keep the droplet sustained and stops the simulation becoming unstable. If the `pf_mobility_coeff` becomes too low, the phase may never move and if too high, the two fluids diffuse and become indistinguishable. More information is available from [Two-Phase Flow Modelling - Comsol](https://uk.comsol.com/support/knowledgebase/1239). A simple table summarises the effect of each parameter.

| Parameter | Increase | Decrease |
| --- | --- | --- |
| `interface_thickness` | PF interface too large, increased diffusion | Fails to create PF |
| `surface_tension` | Increases PF front/shape | Decreases PF front/shape |
| `pf_mobility_coeff` | Increases PF mobility | Stops or decreases PF mobility |

If all parameters do not create a solution, the mesh may required higher element density to allow flexibility of the `interface_size` and adjustment of the `pf_mobility_coeff`. The trade off is increased simulation time and mesh size increasing RAM usage which the workstation or simulation may not support depending on the solver used.

### `Problem()`

As mentioned in [Creating a CFD problem](https://github.com/MattH688/BERNAISE/wiki/Creating-a-Computational-Fluid-Dynamics-(CFD)-problem), the most important function is [`problem()`](https://github.com/MattH688/BERNAISE/wiki/Creating-a-Computational-Fluid-Dynamics-(CFD)-problem#problem). This function contains a dictionary called `parameters` which needs the following amended or added...

| Parameter | Description |
| --- | --- |
| `enable_PF` | Enable Phase Flow study |
| `contact_angle` | Phase flow parameter to control the "wetted wall" boundary conditions |
| `interface_thickness` | Phase flow parameter to control the thickness between both phases in metres |
| `surface_tension` | Surface tension in Newtons per metre |
| `pf_mobility_coeff` | Important for forming phase liquids. Acts similar to a stabilisation factor |
| `density` | Density of the two fluids. In NS problems, both values are the same. In PF, the values are either fluid where the first value is '-1' and the second value is '+1'. In kilograms per metre cubed |
| `viscosity` | Viscosity of the two fluids. In NS problems, both values are the same. In PF, the values are either fluid where the first value is '-1' and the second value is '+1'. In kilograms per metre a second |

In the [flow focusing (NS/PF)](https://github.com/MattH688/BERNAISE/blob/master/problems/flow_focusing.py) example, there are 2 calls to `FaceLength()` function. This is to retrieve both inlets on the X and Y axis. The both X axis inlets have the same `H`, boundary face length, and `Hmin`, boundary face minimum co-ordinate, so does not need to be called twice. See image below where X axis inlets, North and South (marked with pink triangle), have the same dimensions and on the same axis compared to Y axis inlet, West. 

![](https://github.com/MattH688/BERNAISE/blob/master/documentation/DropletInlets.png)

### `initialize()`

`initialize()` function allows for assignment of a pre-defined assumption for the problems. Read more in [`initialize()` main](https://github.com/MattH688/BERNAISE/wiki/Creating-a-Computational-Fluid-Dynamics-(CFD)-problem#initialize). In phase field problems, the problem assumes an initial start which is '+1' indicating the second values defined in `density` and `viscosity`, see [`problem()`](https://github.com/MattH688/BERNAISE/wiki/Adding-Phase-Flow#problem).


    w_init_field = dict()
    if not restart_folder:
        if enable_NS:
            try:
                subspace = field_to_subspace["u"].collapse()
            except:
                subspace = field_to_subspace["u"]
            #length inlet, water inflow,
            #   X (0) or Y (1) dir flow, 
            #   Positive/neg flow along axis (+1/-1),
            #   Hmin value
            u_init = velocity_init(H[0], inlet_velocity, 0, 1, Hmin[0])
            w_init_field["u"] = df.interpolate(u_init, subspace)
        # Phase field
        if enable_PF:
            w_init_field["phi"] = df.interpolate(
                df.Constant(1.),
                field_to_subspace["phi"].collapse())

