# SPECFEM2D - sensitivity kernels

## Summary

We use the following expressions in SPECFEM2D:

|                     | default case                 | AXISYM case                             |
|---------------------|-------------------------|------------------------------------|
| Lamé parameter $\lambda$ | $\lambda = \kappa - \mu$ | $\lambda = \kappa - \frac{2}{3} \mu$ |
| **primary kernels**: | | |
| Kernel $K_{\kappa}$ | $$\begin{aligned} K_{\kappa} &= - \kappa \int_0^T (\nabla \cdot \mathbf{s}^{adj}) (\nabla \cdot \mathbf{s}) \, dt \\ &= - \kappa \int_0^T (\epsilon_{xx}^{adj} + \epsilon_{zz}^{adj}) (\epsilon_{xx} + \epsilon_{zz}) \, dt  \end{aligned}$$ | $$\begin{aligned} K_{\kappa} &= - \kappa \int_0^T (\nabla \cdot \mathbf{s}^{adj}) (\nabla \cdot \mathbf{s}) \, dt \\ &= - \kappa \int_0^T (\epsilon_{rr}^{adj} + \epsilon_{\theta\theta}^{adj} + \epsilon_{zz}^{adj}) (\epsilon_{rr} + \epsilon_{\theta\theta} + \epsilon_{zz}) \, dt \end{aligned}$$ |
| Kernel $K_{\mu}$ | $$\begin{aligned} K_{\mu} &= - 2 \mu \int_0^T \mathbf{D}_{2d}^{adj} : \mathbf{D}_{2d} \, dt \\ &= - 2 \mu \int_0^T [ \epsilon_{xx}^{adj} \epsilon_{xx} + \epsilon_{zz}^{adj} \epsilon_{zz} + 2 \epsilon_{xz}^{adj} \epsilon_{xz} \\ & \qquad - \frac{1}{2} (\epsilon_{xx}^{adj} + \epsilon_{zz}^{adj}) (\epsilon_{xx} + \epsilon_{zz}) ] \, dt \end{aligned}$$ | $$\begin{aligned} K_{\mu} &= - 2 \mu \int_0^T \mathbf{D}^{adj} : \mathbf{D} \, dt \\ &= - 2 \mu \int_0^T [ \epsilon_{rr}^{adj} \epsilon_{rr} + \epsilon_{\theta\theta}^{adj} \epsilon_{\theta\theta} + \epsilon_{zz}^{adj} \epsilon_{zz} + 2 \epsilon_{rz}^{adj} \epsilon_{rz} \\ & \qquad - \frac{1}{3} (\epsilon_{rr}^{adj} + \epsilon_{\theta\theta}^{adj} + \epsilon_{zz}^{adj}) (\epsilon_{rr} + \epsilon_{\theta\theta} + \epsilon_{zz}) ] \, dt \end{aligned}$$ |
| $K_{\rho}$ | $K_{\rho} = - \rho \int_0^T \mathbf{s}^{adj} \cdot \partial_t^2 \mathbf{s} \, dt$ | $K_{\rho} = - \rho \int_0^T \mathbf{s}^{adj} \cdot \partial_t^2 \mathbf{s} \, dt$ |
| **secondary kernels**: | | |
| $K_{\alpha}$ | $K_{\alpha} = 2 \left( \frac{\kappa + \mu}{\kappa} \right) K_{\kappa}$ | $K_{\alpha} = 2 \left( \frac{\kappa + \frac{4}{3} \mu}{\kappa} \right) K_{\kappa}$ |
| $K_{\beta}$ | $K_{\beta} = 2 \left( K_{\mu} - \frac{\mu}{\kappa} K_{\kappa} \right)$ | $K_{\beta} = 2 \left( K_{\mu} - \frac{4}{3} \frac{\mu}{\kappa} K_{\kappa} \right)$ |
| $K_{\rho'}$ | $K_{\rho'} = K_{\rho} + K_{\kappa} + K_{\mu}$ | $K_{\rho'} = K_{\rho} + K_{\kappa} + K_{\mu}$ |


To unify the expressions a bit, we can define for dimension $n$ the bulk modulus $\kappa_n$ by

$$
\kappa_n = \lambda + \frac{2}{n} \mu
$$

with $n = 2$ for the default 2D case and $n = 3$ for AXISYM. Introducing in addition the dimensionless constant

$$
c_n = 2 \, \frac{n - 1}{n}
$$

such that $c_2 = 1$ and $c_3 = \frac{4}{3}$, the P- and S-wave speeds are

$$
\alpha = \sqrt{\frac{\kappa_n + c_n \mu}{\rho}}, \qquad \beta = \sqrt{\frac{\mu}{\rho}}
$$

and the kernel expressions can be written as

| quantity | $n$-dimensional expression |
|----------|----------------------------|
| Lamé parameter $\lambda$ | $\lambda = \kappa_n - \frac{2}{n} \mu$ |
| **primary kernels**: | |
| $K_{\kappa}$ | $K_{\kappa} = - \kappa_n \int_0^T (\nabla \cdot \mathbf{s}^{adj}) (\nabla \cdot \mathbf{s}) \, dt$ |
| $K_{\mu}$ | $K_{\mu} = - 2 \mu \int_0^T \mathbf{D}_n^{adj} : \mathbf{D}_n \, dt$ |
| $K_{\rho}$ | $K_{\rho} = - \rho \int_0^T \mathbf{s}^{adj} \cdot \partial_t^2 \mathbf{s} \, dt$ |
| **secondary kernels**: | |
| $K_{\alpha}$ | $K_{\alpha} = 2 \left( 1 + c_n \frac{\mu}{\kappa_n} \right) K_{\kappa}$ |
| $K_{\beta}$ | $K_{\beta} = 2 \left( K_{\mu} - c_n \frac{\mu}{\kappa_n} K_{\kappa} \right)$ |
| $K_{\rho'}$ | $K_{\rho'} = K_{\rho} + K_{\kappa} + K_{\mu}$ |

with the $n \times n$ strain deviator

$$
\mathbf{D}_n = \boldsymbol{\epsilon} - \frac{1}{n} \mathrm{tr}(\boldsymbol{\epsilon}) \, \mathbf{I}_n
$$

## Details

Let's start by looking at the sensitivity kernels as defined in Tromp et al. (2005):

$$
K_{\kappa} = - \kappa \int_0^T (\nabla \cdot \mathbf{s}^{adj}) (\nabla \cdot \mathbf{s}) \, dt
$$

$$
K_{\mu} = - 2 \mu \int_0^T \mathbf{D}^{adj} : \mathbf{D} \, dt
$$

where $\mathbf{D}$ is the traceless strain deviator.

Note that the use of the deviatoric strain $\mathbf{D}$ for the $K_{\mu}$ kernel results from using the definition of the Lamé parameter

$$
\lambda = \kappa - \frac{2}{3} \mu
$$

where the elastic tensor gets written as

$$
C_{jklm} = \left( \kappa - \frac{2}{3} \mu \right) \delta_{jk} \delta_{lm} + \mu \left( \delta_{jl} \delta_{km} + \delta_{jm} \delta_{kl} \right)
$$

and the deviatoric strain $\mathbf{D}$ is defined by

$$
\mathbf{D} = \frac{1}{2} \left[ \nabla \mathbf{s} + (\nabla \mathbf{s})^T \right] - \frac{1}{3} (\nabla \cdot \mathbf{s}) \, \mathbf{I}
$$

### Where does this form of $K_{\mu}$ with the strain deviators come from?

In general, the stress-strain relation for isotropic elastic materials using the Lamé parameters $(\lambda, \mu)$ can be written as

$$
\sigma_{ij} = \lambda \, \mathrm{tr}(\boldsymbol{\epsilon}) \, \delta_{ij} + 2 \mu \, \epsilon_{ij}
$$

with $\boldsymbol{\sigma}$ being the stress tensor, $\boldsymbol{\epsilon}$ the symmetric strain tensor, and $\mathrm{tr}(\boldsymbol{\epsilon})$ the trace of the strain tensor.

Inserting the definition $\lambda = \kappa - \frac{2}{3} \mu$, the stress-strain relation using parameters $(\kappa, \mu)$ becomes

$$
\begin{aligned}
\sigma_{ij} &= \left( \kappa - \frac{2}{3} \mu \right) \mathrm{tr}(\boldsymbol{\epsilon}) \, \delta_{ij} + 2 \mu \, \epsilon_{ij} \\
            &= \kappa \, \mathrm{tr}(\boldsymbol{\epsilon}) \, \delta_{ij} + 2 \mu \left[ \epsilon_{ij} - \frac{1}{3} \mathrm{tr}(\boldsymbol{\epsilon}) \, \delta_{ij} \right]
\end{aligned}
$$

This fits well with the deviatoric strain $\mathbf{D}$ as defined above,

$$
\mathbf{D} := \boldsymbol{\epsilon} - \frac{1}{3} \mathrm{tr}(\boldsymbol{\epsilon}) \, \mathbf{I}
$$

where we can also write $\mathbf{D}$ as

$$
\mathbf{D} = \frac{1}{2} \left[ \nabla \mathbf{s} + (\nabla \mathbf{s})^T \right] - \frac{1}{3} (\nabla \cdot \mathbf{s}) \, \mathbf{I}
$$

with the symmetric strain definition $\boldsymbol{\epsilon} = \frac{1}{2} \left[ \nabla \mathbf{s} + (\nabla \mathbf{s})^T \right]$ and the trace $\mathrm{tr}(\boldsymbol{\epsilon}) = \nabla \cdot \mathbf{s}$.

The stress-strain relation for an isotropic elastic material with $(\kappa, \mu)$ parameterization can thus be written as

$$
\boldsymbol{\sigma} = \kappa \, (\nabla \cdot \mathbf{s}) \, \mathbf{I} + 2 \mu \, \mathbf{D}
$$

The variation of the stress tensor is

$$
\delta \boldsymbol{\sigma} = \delta \kappa \, (\nabla \cdot \mathbf{s}) \, \mathbf{I} + 2 \, \delta \mu \, \mathbf{D}
$$

and the action variation using the adjoint strain $\boldsymbol{\epsilon}^{adj}$ becomes

$$
\begin{aligned}
\boldsymbol{\epsilon}^{adj} : \delta \boldsymbol{\sigma} &= \delta \kappa \, \boldsymbol{\epsilon}^{adj} : (\nabla \cdot \mathbf{s}) \, \mathbf{I} + 2 \, \delta \mu \, \boldsymbol{\epsilon}^{adj} : \mathbf{D} \\
&= \delta \kappa \, (\nabla \cdot \mathbf{s}^{adj}) (\nabla \cdot \mathbf{s}) + 2 \, \delta \mu \, \mathbf{D}^{adj} : \mathbf{D}
\end{aligned}
$$

leading to the kernel expressions for $K_{\kappa}$ and $K_{\mu}$ from above.

### The 2D plane-strain case

In SPECFEM2D, we use the 2D plane-strain assumption. Within this assumption, we can still write the strain tensor as a $3 \times 3$ tensor

$$
\boldsymbol{\epsilon} =
\begin{pmatrix}
\epsilon_{xx} & 0 & \epsilon_{xz} \\
0             & 0 & 0             \\
\epsilon_{zx} & 0 & \epsilon_{zz}
\end{pmatrix}
$$

setting the out-of-plane component $\epsilon_{yy} = 0$, with symmetric strain $\epsilon_{xz} = \epsilon_{zx}$.

The trace of the strain tensor becomes

$$
\mathrm{tr}(\boldsymbol{\epsilon}) = \epsilon_{xx} + \epsilon_{yy} + \epsilon_{zz} = \epsilon_{xx} + \epsilon_{zz}
$$

since $\epsilon_{yy}$ vanishes.

The deviatoric strain becomes

$$
\mathbf{D} = \boldsymbol{\epsilon} - \frac{1}{3} \mathrm{tr}(\boldsymbol{\epsilon}) \, \mathbf{I} =
\begin{pmatrix}
D_{xx} & 0      & D_{xz} \\
0      & D_{yy} & 0      \\
D_{zx} & 0      & D_{zz}
\end{pmatrix}
$$

with components

$$
\begin{aligned}
D_{xx} &= \epsilon_{xx} - \frac{1}{3} \mathrm{tr}(\boldsymbol{\epsilon}) \\
D_{zz} &= \epsilon_{zz} - \frac{1}{3} \mathrm{tr}(\boldsymbol{\epsilon}) \\
D_{xz} &= D_{zx} = \epsilon_{xz} \\
D_{yy} &= - \frac{1}{3} \mathrm{tr}(\boldsymbol{\epsilon})
\end{aligned}
$$

Note that the out-of-plane component $D_{yy}$ is non-zero.

In particular, we must also consider this non-zero component $D_{yy} = - \frac{1}{3} (\epsilon_{xx} + \epsilon_{zz})$ when computing the kernel $K_{\mu}$ for this case.

Let's focus on the variation of $\mu$, that is, the product

$$
\boldsymbol{\epsilon}^{adj} : \mathbf{D} = \boldsymbol{\epsilon}^{adj} : \left[ \boldsymbol{\epsilon} - \frac{1}{3} \mathrm{tr}(\boldsymbol{\epsilon}) \, \mathbf{I} \right]
$$

With the $3 \times 3$ plane-strain tensor $\boldsymbol{\epsilon}$ from above, this becomes

$$
\begin{aligned}
\boldsymbol{\epsilon}^{adj} : \mathbf{D}
&= \epsilon_{xx}^{adj} \left[ \epsilon_{xx} - \frac{1}{3} (\epsilon_{xx} + \epsilon_{zz}) \right]
 + \epsilon_{zz}^{adj} \left[ \epsilon_{zz} - \frac{1}{3} (\epsilon_{xx} + \epsilon_{zz}) \right]
 + 2 \, \epsilon_{xz}^{adj} \epsilon_{xz} \\
&= \epsilon_{xx}^{adj} \epsilon_{xx} + \epsilon_{zz}^{adj} \epsilon_{zz} + 2 \, \epsilon_{xz}^{adj} \epsilon_{xz}
 - \frac{1}{3} \left[ \epsilon_{xx}^{adj} \epsilon_{xx} + \epsilon_{xx}^{adj} \epsilon_{zz} + \epsilon_{zz}^{adj} \epsilon_{xx} + \epsilon_{zz}^{adj} \epsilon_{zz} \right] \\
&= \epsilon_{xx}^{adj} \epsilon_{xx} + \epsilon_{zz}^{adj} \epsilon_{zz} + 2 \, \epsilon_{xz}^{adj} \epsilon_{xz}
 - \frac{1}{3} \, \mathrm{tr}(\boldsymbol{\epsilon}^{adj}) \, \mathrm{tr}(\boldsymbol{\epsilon})
\end{aligned}
$$

Compare this to the double contraction $\mathbf{D}^{adj} : \mathbf{D}$:

$$
\begin{aligned}
\mathbf{D}^{adj} : \mathbf{D}
&= D_{xx}^{adj} D_{xx} + D_{yy}^{adj} D_{yy} + D_{zz}^{adj} D_{zz} + 2 \, D_{xz}^{adj} D_{xz} \\
&= \left[ \epsilon_{xx}^{adj} - \frac{1}{3} \mathrm{tr}(\boldsymbol{\epsilon}^{adj}) \right] \left[ \epsilon_{xx} - \frac{1}{3} \mathrm{tr}(\boldsymbol{\epsilon}) \right]
 + \left[ - \frac{1}{3} \mathrm{tr}(\boldsymbol{\epsilon}^{adj}) \right] \left[ - \frac{1}{3} \mathrm{tr}(\boldsymbol{\epsilon}) \right] \\
&\quad + \left[ \epsilon_{zz}^{adj} - \frac{1}{3} \mathrm{tr}(\boldsymbol{\epsilon}^{adj}) \right] \left[ \epsilon_{zz} - \frac{1}{3} \mathrm{tr}(\boldsymbol{\epsilon}) \right]
 + 2 \, \epsilon_{xz}^{adj} \epsilon_{xz} \\
&= \ldots \text{(after some algebra :)} \\
&= \epsilon_{xx}^{adj} \epsilon_{xx} + \epsilon_{zz}^{adj} \epsilon_{zz} + 2 \, \epsilon_{xz}^{adj} \epsilon_{xz}
 - \frac{1}{3} \, \mathrm{tr}(\boldsymbol{\epsilon}^{adj}) \, \mathrm{tr}(\boldsymbol{\epsilon})
\end{aligned}
$$

We see that $\boldsymbol{\epsilon}^{adj} : \mathbf{D}$ is equal to $\mathbf{D}^{adj} : \mathbf{D}$, thus we obtain the kernel

$$
K_{\mu} = - 2 \mu \int_0^T \mathbf{D}^{adj} : \mathbf{D} \, dt
$$

### The default definition in SPECFEM2D

Now, the SPECFEM2D code uses by default (see e.g. routine `read_materials()`)

$$
\kappa = \lambda + \mu
$$

and for the AXISYM case

$$
\kappa = \lambda + \frac{2}{3} \mu
$$

Thus, only the AXISYM case uses the above 3D definition for $\lambda$ and the corresponding deviatoric strain $\mathbf{D}$ for the kernel expressions.


#### What about changes due to the $\kappa$ definition used by default in SPECFEM2D, i.e., using a Lamé parameter definition of $\lambda = \kappa - \mu$?

The stress-strain relation then becomes

$$
\begin{aligned}
\sigma_{ij} &= \lambda \, \mathrm{tr}(\boldsymbol{\epsilon}) \, \delta_{ij} + 2 \mu \, \epsilon_{ij} \\
            &= (\kappa - \mu) \, \mathrm{tr}(\boldsymbol{\epsilon}) \, \delta_{ij} + 2 \mu \, \epsilon_{ij} \\
            &= \kappa \, \mathrm{tr}(\boldsymbol{\epsilon}) \, \delta_{ij} + 2 \mu \left[ \epsilon_{ij} - \frac{1}{2} \mathrm{tr}(\boldsymbol{\epsilon}) \, \delta_{ij} \right]
\end{aligned}
$$

Comparing this to the 3D definition above, the deviatoric strain would need to be adapted to

$$
\mathbf{\tilde{D}} := \boldsymbol{\epsilon} - \frac{1}{2} \mathrm{tr}(\boldsymbol{\epsilon}) \, \mathbf{I}
$$

and we can write the new stress-strain relation as

$$
\boldsymbol{\sigma} = \kappa \, (\nabla \cdot \mathbf{s}) \, \mathbf{I} + 2 \mu \, \mathbf{\tilde{D}}
$$

Again, the variation of the stress tensor becomes

$$
\delta \boldsymbol{\sigma} = \delta \kappa \, (\nabla \cdot \mathbf{s}) \, \mathbf{I} + 2 \, \delta \mu \, \mathbf{\tilde{D}}
$$

However, we must be careful now with the action variation

$$
\boldsymbol{\epsilon}^{adj} : \delta \boldsymbol{\sigma} = \delta \kappa \, \boldsymbol{\epsilon}^{adj} : (\nabla \cdot \mathbf{s}) \, \mathbf{I} + 2 \, \delta \mu \, \boldsymbol{\epsilon}^{adj} : \mathbf{\tilde{D}}
$$

Focusing on the variation of $\mu$, the corresponding double contraction is

$$
\begin{aligned}
\boldsymbol{\epsilon}^{adj} : \mathbf{\tilde{D}}
&= \epsilon_{xx}^{adj} \left[ \epsilon_{xx} - \frac{1}{2} (\epsilon_{xx} + \epsilon_{zz}) \right]
 + \epsilon_{zz}^{adj} \left[ \epsilon_{zz} - \frac{1}{2} (\epsilon_{xx} + \epsilon_{zz}) \right]
 + 2 \, \epsilon_{xz}^{adj} \epsilon_{xz} \\
&= \epsilon_{xx}^{adj} \epsilon_{xx} + \epsilon_{zz}^{adj} \epsilon_{zz} + 2 \, \epsilon_{xz}^{adj} \epsilon_{xz}
 - \frac{1}{2} \left[ \epsilon_{xx}^{adj} \epsilon_{xx} + \epsilon_{xx}^{adj} \epsilon_{zz} + \epsilon_{zz}^{adj} \epsilon_{xx} + \epsilon_{zz}^{adj} \epsilon_{zz} \right] \\
&= \epsilon_{xx}^{adj} \epsilon_{xx} + \epsilon_{zz}^{adj} \epsilon_{zz} + 2 \, \epsilon_{xz}^{adj} \epsilon_{xz}
 - \frac{1}{2} \, \mathrm{tr}(\boldsymbol{\epsilon}^{adj}) \, \mathrm{tr}(\boldsymbol{\epsilon})
\end{aligned}
$$

Note that for $\boldsymbol{\epsilon}^{adj} : \mathbf{\tilde{D}}$, the $\tilde{D}_{yy}$ component doesn't matter as it is multiplied by zero.


#### Using the $3 \times 3$ strain deviator

Compare this to the double contraction $\mathbf{\tilde{D}}^{adj} : \mathbf{\tilde{D}}$ using the corresponding $3 \times 3$ strain deviator tensor $\mathbf{\tilde{D}}$ for the plane-strain assumption
$$
\mathbf{\tilde{D}} = \boldsymbol{\epsilon} - \frac{1}{2} \mathrm{tr}(\boldsymbol{\epsilon}) \, \mathbf{I} =
\begin{pmatrix}
\tilde{D}_{xx} & 0      & \tilde{D}_{xz} \\
0      & \tilde{D}_{yy} & 0      \\
\tilde{D}_{zx} & 0      & \tilde{D}_{zz}
\end{pmatrix}
$$

with components

$$
\begin{aligned}
\tilde{D}_{xx} &= \epsilon_{xx} - \frac{1}{2} \mathrm{tr}(\boldsymbol{\epsilon}) \\
\tilde{D}_{zz} &= \epsilon_{zz} - \frac{1}{2} \mathrm{tr}(\boldsymbol{\epsilon}) \\
\tilde{D}_{xz} &= \tilde{D}_{zx} = \epsilon_{xz} \\
\tilde{D}_{yy} &= - \frac{1}{2} \mathrm{tr}(\boldsymbol{\epsilon})
\end{aligned}
$$

where again the out-of-plane component $\tilde{D}_{yy}$ is non-zero. The double contraction then becomes

$$
\begin{aligned}
\mathbf{\tilde{D}}^{adj} : \mathbf{\tilde{D}}
&= \tilde{D}_{xx}^{adj} \tilde{D}_{xx} + \tilde{D}_{yy}^{adj} \tilde{D}_{yy} + \tilde{D}_{zz}^{adj} \tilde{D}_{zz} + 2 \, \tilde{D}_{xz}^{adj} \tilde{D}_{xz} \\
&= \left[ \epsilon_{xx}^{adj} - \frac{1}{2} \mathrm{tr}(\boldsymbol{\epsilon}^{adj}) \right] \left[ \epsilon_{xx} - \frac{1}{2} \mathrm{tr}(\boldsymbol{\epsilon}) \right]
 + \left[ - \frac{1}{2} \mathrm{tr}(\boldsymbol{\epsilon}^{adj}) \right] \left[ - \frac{1}{2} \mathrm{tr}(\boldsymbol{\epsilon}) \right] \\
&\quad + \left[ \epsilon_{zz}^{adj} - \frac{1}{2} \mathrm{tr}(\boldsymbol{\epsilon}^{adj}) \right] \left[ \epsilon_{zz} - \frac{1}{2} \mathrm{tr}(\boldsymbol{\epsilon}) \right]
 + 2 \, \epsilon_{xz}^{adj} \epsilon_{xz} \\
&= \ldots \text{(after some algebra :)} \\
&= \epsilon_{xx}^{adj} \epsilon_{xx} + \epsilon_{zz}^{adj} \epsilon_{zz} + 2 \, \epsilon_{xz}^{adj} \epsilon_{xz}
 - \frac{1}{4} \, \mathrm{tr}(\boldsymbol{\epsilon}^{adj}) \, \mathrm{tr}(\boldsymbol{\epsilon})
\end{aligned}
$$

Thus, $\boldsymbol{\epsilon}^{adj} : \mathbf{\tilde{D}}$ is different from $\mathbf{\tilde{D}}^{adj} : \mathbf{\tilde{D}}$ when using the $3 \times 3$ strain deviator tensor. The reason being is that the trace of $\mathbf{\tilde{D}}$ doesn't vanish anymore, since
$$
\begin{aligned}
\mathrm{tr}(\boldsymbol{\tilde{D}}) &= \tilde{D}_{xx} + \tilde{D}_{yy} + \tilde{D}_{zz} \\
&= [\epsilon_{xx} - \frac{1}{2}(\epsilon_{xx} + \epsilon_{zz})] - \frac{1}{2}(\epsilon_{xx} + \epsilon_{zz}) + [\epsilon_{zz} - \frac{1}{2} (\epsilon_{xx} + \epsilon_{zz})] \\
&= - \frac{1}{2}(\epsilon_{xx} + \epsilon_{zz})
\end{aligned}
$$

Therefore, in this default $\lambda = \kappa - \mu$ case to express the $K_{\mu}$ kernel with a deviatoric strain, we cannot use the $3 \times 3$ deviatoric strain tensor. We'll see next that the "pure" 2D strain deviator allows that.


#### Using the "pure" $2 \times 2$ strain deviator

Using the $2 \times 2$ strain deviator tensor $\mathbf{D}_{2d}$ defined by
$$
\mathbf{D}_{2d} = \boldsymbol{\epsilon} - \frac{1}{2} \mathrm{tr}(\boldsymbol{\epsilon}) \, \mathbf{I}_2 =
\begin{pmatrix}
D_{xx} & D_{xz} \\
D_{zx} & D_{zz}
\end{pmatrix}
$$

with components

$$
\begin{aligned}
D_{xx} &= \epsilon_{xx} - \frac{1}{2} \mathrm{tr}(\boldsymbol{\epsilon}) \\
D_{zz} &= \epsilon_{zz} - \frac{1}{2} \mathrm{tr}(\boldsymbol{\epsilon}) \\
D_{xz} &= D_{zx} = \epsilon_{xz}
\end{aligned}
$$

the corresponding double contraction becomes

$$
\begin{aligned}
\mathbf{D}_{2d}^{adj} : \mathbf{D}_{2d}
&= D_{xx}^{adj} D_{xx} + D_{zz}^{adj} D_{zz} + 2 \, D_{xz}^{adj} D_{xz} \\
&= \left[ \epsilon_{xx}^{adj} - \frac{1}{2} \mathrm{tr}(\boldsymbol{\epsilon}^{adj}) \right] \left[ \epsilon_{xx} - \frac{1}{2} \mathrm{tr}(\boldsymbol{\epsilon}) \right]
 + \left[ \epsilon_{zz}^{adj} - \frac{1}{2} \mathrm{tr}(\boldsymbol{\epsilon}^{adj}) \right] \left[ \epsilon_{zz} - \frac{1}{2} \mathrm{tr}(\boldsymbol{\epsilon}) \right]
 + 2 \, \epsilon_{xz}^{adj} \epsilon_{xz} \\
&= \ldots \text{(after some algebra :)} \\
&= \epsilon_{xx}^{adj} \epsilon_{xx} + \epsilon_{zz}^{adj} \epsilon_{zz} + 2 \, \epsilon_{xz}^{adj} \epsilon_{xz}
 - \frac{1}{2} \, \mathrm{tr}(\boldsymbol{\epsilon}^{adj}) \, \mathrm{tr}(\boldsymbol{\epsilon})
\end{aligned}
$$

Thus, $\boldsymbol{\epsilon}^{adj} : \mathbf{D}_{2d}$ only matches the "pure" $2 \times 2$ strain deviator product $\mathbf{D}_{2d}^{adj} : \mathbf{D}_{2d}$.

Therefore, the corresponding kernel $K_{\mu}$ can still be written with a double contraction of the traceless strain deviators

$$
K_{\mu} = - 2 \mu \int_0^T \mathbf{D}_{2d}^{adj} : \mathbf{D}_{2d} \, dt
$$

but only when using the "pure" 2D strain deviator

$$
\mathbf{D}_{2d} = \boldsymbol{\epsilon} - \frac{1}{2} \mathrm{tr}(\boldsymbol{\epsilon}) \, \mathbf{I}_2, \qquad (D_{2d})_{ij} \text{ with } i,j \in \{x, z\}
$$

We can thus use the $2 \times 2$ strain deviator for the default $\lambda = \kappa - \mu$ definition, and for the AXISYM case with $\lambda = \kappa - \frac{2}{3} \mu$ the corresponding $3 \times 3$ strain deviator as shown below.

#### The AXISYM case

In the axisymmetric case we use cylindrical coordinates $(r, \theta, z)$, where the SPECFEM2D $x$-axis corresponds to the radial direction $r$. The displacement is $\mathbf{s} = (s_r, 0, s_z)$ and nothing depends on $\theta$. The strain tensor is

$$
\boldsymbol{\epsilon} =
\begin{pmatrix}
\epsilon_{rr} & 0                       & \epsilon_{rz} \\
0             & \epsilon_{\theta\theta} & 0             \\
\epsilon_{zr} & 0                       & \epsilon_{zz}
\end{pmatrix}
$$

with components

$$
\begin{aligned}
\epsilon_{rr} &= \partial_r s_r \\
\epsilon_{\theta\theta} &= \frac{s_r}{r} \qquad \text{(hoop strain)} \\
\epsilon_{zz} &= \partial_z s_z \\
\epsilon_{rz} &= \epsilon_{zr} = \frac{1}{2} \left( \partial_z s_r + \partial_r s_z \right)
\end{aligned}
$$

The hoop strain is non-zero although $s_\theta = 0$. It contributes to the trace

$$
\mathrm{tr}(\boldsymbol{\epsilon}) = \nabla \cdot \mathbf{s} = \epsilon_{rr} + \epsilon_{\theta\theta} + \epsilon_{zz}
$$

On the axis ($r = 0$), where $s_r = 0$, the hoop strain is evaluated by its limit, $\epsilon_{\theta\theta} = \partial_r s_r$.

The deviatoric strain is

$$
\mathbf{D} =
\begin{pmatrix}
D_{rr} & 0                & D_{rz} \\
0      & D_{\theta\theta} & 0      \\
D_{zr} & 0                & D_{zz}
\end{pmatrix}
$$

with components

$$
\begin{aligned}
D_{rr} &= \epsilon_{rr} - \frac{1}{3} \mathrm{tr}(\boldsymbol{\epsilon}) \\
D_{\theta\theta} &= \epsilon_{\theta\theta} - \frac{1}{3} \mathrm{tr}(\boldsymbol{\epsilon}) \\
D_{zz} &= \epsilon_{zz} - \frac{1}{3} \mathrm{tr}(\boldsymbol{\epsilon}) \\
D_{rz} &= D_{zr} = \epsilon_{rz}
\end{aligned}
$$

The action variation contains $\boldsymbol{\epsilon}^{adj} : \mathbf{D}$. By including the hoop strain, this is

$$
\begin{aligned}
\boldsymbol{\epsilon}^{adj} : \mathbf{D}
&= \epsilon_{rr}^{adj} D_{rr} + \epsilon_{\theta\theta}^{adj} D_{\theta\theta} + \epsilon_{zz}^{adj} D_{zz} + 2 \, \epsilon_{rz}^{adj} D_{rz} \\
&= \epsilon_{rr}^{adj} \epsilon_{rr} + \epsilon_{\theta\theta}^{adj} \epsilon_{\theta\theta} + \epsilon_{zz}^{adj} \epsilon_{zz} + 2 \, \epsilon_{rz}^{adj} \epsilon_{rz}
 - \frac{1}{3} \, \mathrm{tr}(\boldsymbol{\epsilon}^{adj}) \, \mathrm{tr}(\boldsymbol{\epsilon})
\end{aligned}
$$

The double contraction entering $K_{\mu}$ is then

$$
\begin{aligned}
\mathbf{D}^{adj} : \mathbf{D}
&= D_{rr}^{adj} D_{rr} + D_{\theta\theta}^{adj} D_{\theta\theta} + D_{zz}^{adj} D_{zz} + 2 \, D_{rz}^{adj} D_{rz} \\
&= \epsilon_{rr}^{adj} \epsilon_{rr} + \epsilon_{\theta\theta}^{adj} \epsilon_{\theta\theta} + \epsilon_{zz}^{adj} \epsilon_{zz} + 2 \, \epsilon_{rz}^{adj} \epsilon_{rz}
 - \frac{1}{3} \, \mathrm{tr}(\boldsymbol{\epsilon}^{adj}) \, \mathrm{tr}(\boldsymbol{\epsilon})
\end{aligned}
$$

Both expressions are identical, so $\boldsymbol{\epsilon}^{adj} : \mathbf{D} = \mathbf{D}^{adj} : \mathbf{D}$ also holds in the AXISYM case. The general reason is that $\mathbf{D}$ is traceless in three dimensions:

$$
\mathbf{D}^{adj} : \mathbf{D}
= \left[ \boldsymbol{\epsilon}^{adj} - \frac{1}{3} \mathrm{tr}(\boldsymbol{\epsilon}^{adj}) \, \mathbf{I} \right] : \mathbf{D}
= \boldsymbol{\epsilon}^{adj} : \mathbf{D} - \frac{1}{3} \mathrm{tr}(\boldsymbol{\epsilon}^{adj}) \, \mathrm{tr}(\mathbf{D})
= \boldsymbol{\epsilon}^{adj} : \mathbf{D}
$$

since $\mathrm{tr}(\mathbf{D}) = \mathrm{tr}(\boldsymbol{\epsilon}) - \frac{3}{3} \mathrm{tr}(\boldsymbol{\epsilon}) = 0$.
