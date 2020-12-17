## Why Lagrangian particle tracking (LPT)?

Microfluidic separation is popular due to the fine control of inertia flow forces as well as the possibility to use external forces such as an electric field. Many applications focus on separating heterogenous biological solutions into separate homogenous sub-populations. One example is the separation of whole blood to obtain circulating tumour cells as explored in [Isolation and retrieval of circulating tumor cells using centrifugal forces by Hou et al. 2016](https://www.nature.com/articles/srep01259) (Problem coming soon!)

The inertia based separation methods uses Dean drag forces where secondary flow perpendicular to the bulk flow lifts and drags particles based on their size and density. The secondary flow often forms vortexes within the channel at the top and bottom of the microfluidic channel but is dependent on the 2D geometry. However, using streamlines of the bulk flow lose the spatial secondary flow and the effects of particle size and density. Streamlines will not model forces acting upon particles.

Lagrangian particles track movement based on forces acting upon a particle such as gravity, buoyancy and drag. Using [ParaView](https://www.paraview.org/), LPT can be implemented using the LagrangianParticleTracker model. This can be enabled through the plugins menu but [ParaView](https://www.paraview.org/) will need to be complied from source if using a custom integration model. For this example, we will need a custom integration model for our system.

## Creating a custom integration model in ParaView

The easiest method to implement a custom [ParaView LPT](https://blog.kitware.com/vtk-and-paraview-add-highly-configurable-particle-tracker/) integrator is to re-use a pre-existing integrator. At the time of writing, [ParaView](https://www.paraview.org/) has the `vtkLagrangianMatidaIntegrationMode` which can be used as an example and edited for a desired application.

I edited the formula to have a relaxation factor, drag force and lift. Additionally, I adjusted the buoyancy / gravity force to be more appropriate for particle microparticle suspension.

Lagrangian Particle Movement <img src="https://render.githubusercontent.com/render/math?math== (u - u_p) * \frac{1}{\textrm{relax}} * \frac{\textrm{Drag} * \textrm{reynolds}}{24} %2B \textrm{Net Inertial Lift Force} - \textrm{Buoyancy / Gravity Constant}">

Relax = <img src="https://render.githubusercontent.com/render/math?math=\frac{\rho_{f} * Di_{p}}{18 * \mu}">

Drag = <img src="https://render.githubusercontent.com/render/math?math=1.0 %2B 0.15 * \textrm{reynolds}^{0.687}">

Net Inertial Lift Force = <img src="https://render.githubusercontent.com/render/math?math=\frac{f_{l} * \rho_{f} * \mu^{2} * Di_{p}^4}{H^2}">

Buoyancy / gravity constant = <img src="https://render.githubusercontent.com/render/math?math=\frac{\rho_{p} - \rho_{f}}{\rho_{p}} * g">

Where a particles reynolds number is <img src="https://render.githubusercontent.com/render/math?math=\frac{\rho_{f} * Di_{p} * (u - u_p)}{\mu}">; <img src="https://render.githubusercontent.com/render/math?math=\rho_{f}"> and <img src="https://render.githubusercontent.com/render/math?math=\rho_{p}"> are flow and particle density; <img src="https://render.githubusercontent.com/render/math?math=\mu"> is flow dynamic viscosity; <img src="https://render.githubusercontent.com/render/math?math=Di_{p}"> is particle diameter; <img src="https://render.githubusercontent.com/render/math?math=H"> is hydrodynamic diameter of the channel <img src="https://render.githubusercontent.com/render/math?math=\frac{2 * w * h}{w + h}"> where w is width and h is height; <img src="https://render.githubusercontent.com/render/math?math=f_{l}"> is the lift force constant which is on average 0.5 for microfluidic channels.