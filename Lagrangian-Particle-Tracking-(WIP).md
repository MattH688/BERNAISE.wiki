## Why Lagrangian particle tracking (LPT)?

Microfluidic separation is popular due to the fine control of inertia flow forces as well as the possibility to use external forces such as an electric field. Many applications focus on separating heterogenous biological solutions into separate homogenous sub-populations. One example is the separation of whole blood to obtain circulating tumour cells as explored in [Isolation and retrieval of circulating tumor cells using centrifugal forces by Hou et al. 2016](https://www.nature.com/articles/srep01259). 

The inertia based separation methods uses Dean drag forces where secondary flow perpendicular to the bulk flow lifts and drags particles based on their size and density. The secondary flow often forms vortexes within the channel at the top and bottom of the microfluidic channel but is dependent on the 2D geometry. However, using streamlines of the bulk flow lose the spatial secondary flow and the effects of particle size and density. Streamlines will not model forces acting upon particles.

Lagrangian particles track movement based on forces acting upon a particle such as gravity, buoyancy and drag. Using Paraview, LPT can be implemented using the LagrangianParticleTracker model. This can be enabled through the plugins menu but Paraview will need to be complied from source if using a custom integration model. For this example, we will need a custom integration model for our system.

