# SPECFEM2D - Acoustic Gravity Modal Damping

## Idea

When `GRAVITY` is set to `.true.` in the simulation `Par_file`, the acoustic free surface uses a dynamic boundary condition instead of a homogeneous Dirichlet condition ($\chi = 0$).
This adds a surface mass term
$$
M_g = \int_{\Gamma_{\mathrm{fs}}} \frac{1}{\rho g} \, \ddot{\chi} \, w \, d\Gamma
$$
to the global acoustic mass matrix $\mathbf{M} = \mathbf{M}_V + \mathbf{M}_g$ in routine `prepare_mass_matrix_acoustic_gravity()` in file `invert_mass_matrix.F90`.

In long simulations (e.g., `EXAMPLES/applications/waterlayered_halfspace_tsunami`), spurious high-frequency oscillations can develop at the free surface under this condition. Here we want to damp this numerical noise that depends on the mesh resolution (element size) and the polynomial degree of the spectral-element method.

To that end, we added as an *experimental feature* **modal filtering** where we project the field at nodal GLL points onto a polynomial basis (Legendre polynomials), damp the highest modal polynomial, and project back the filtered field onto the nodal basis.

Tests with a direct (state-projection) modal filter on $\dot{\chi}$ exhibited unstable behaviour for higher damping factors, probably because $M_g / M_V \sim c^2 / (g (h/2) w_N) \sim 10^3$–$10^4$ at surface nodes and the corresponding filter operator has an $\mathbf{M}_V + \mathbf{M}_g$ energy norm that is not $\le 1$ (contractive).

To avoid such unstable state-projection filtering, we now implemented in SPECFEM2D a **2D Galerkin modal damping force** to $\ddot{\chi}$ (`potential_dot_dot_acoustic`) before mass inversion. This applies the modal filter as an additional damping force based on $\dot{\chi}$ in the weak sense just after the stiffness computation for acoustic elements.
This modal filter can be turned on by adding the corresponding modal filter parameters explained below (i.e., at least `GRAVITY_MODAL_FILTER` and `MODAL_FILTER_DAMPING_RATE`) to the simulation `Par_file`, and only applies when `GRAVITY` is turned on.

---

## Theory

### 2D Modal High-Pass Operator

On each spectral element with $\mathrm{NGLLX} \times \mathrm{NGLLZ}$ quadrature points (polynomial degree $N = \max(\mathrm{NGLLX}, \mathrm{NGLLZ}) - 1$), a 2D modal basis is constructed from the tensor product $\mathbf{V}_{2D} = \mathbf{V}_x \otimes \mathbf{V}_z$, where $\mathbf{V}$ is the corresponding Vandermonde matrix:

- **Regular elements**: 1D Legendre polynomials $P_k(\xi_i)$ on the GLL nodes (`xigll`, `zigll`).
- **Axisymmetric axial elements** (`AXISYM = .true.` and `is_on_the_axis(ispec)`): Jacobi polynomials $P_k^{(0,1)}(\xi_i)$ on the Gauss–Lobatto–Jacobi points (`xiglj`, matching `alphaGLJ = 0, betaGLJ = 1` in `define_derivation_matrices.f90`) along $\xi$, and Legendre polynomials along $\zeta$.

Using modal degrees $k_x \in \{0,\dots,\mathrm{NGLLX}-1\}$ and $k_z \in \{0,\dots,\mathrm{NGLLZ}-1\}$ and a cutoff modal degree $N_c \in [0, N-1]$, the 2D box profile is

$$
\gamma(k_x, k_z) =
\begin{cases}
0, & \max(k_x, k_z) \le N_c, \\[4pt]
\left(\dfrac{\max(k_x, k_z) - N_c}{N - N_c}\right)^2, & \max(k_x, k_z) > N_c.
\end{cases}
$$

The nodal high-pass matrix of size $(\mathrm{NGLLX}\cdot\mathrm{NGLLZ}) \times (\mathrm{NGLLX}\cdot\mathrm{NGLLZ})$ is

$$
\mathbf{H}_{2D} = \mathbf{V}_{2D} \, \mathrm{diag}\!\left(\sqrt{\gamma}\right) \, \mathbf{V}_{2D}^{-1}.
$$

Acting on both $\xi$ and $\zeta$ damps high-order vertical, horizontal, and oblique modes uniformly while leaving low-order resolved modes ($\max(k_x, k_z) \le N_c$) untouched.

### Symmetric Positive Semi-Definite Galerkin Damping Force

For each damped acoustic element $e$ with local velocity potential $\dot{\chi}_e$ (`potential_dot_acoustic`), the element damping force added to $\ddot{\chi}_e$ (`potential_dot_dot_acoustic`) is

$$
\mathbf{f}_e^{\mathrm{damp}} = -\eta \, \mathbf{H}_{2D}^T \, \mathrm{diag}(\mathbf{m}_e) \, \mathbf{H}_{2D} \, \dot{\chi}_e,
$$

where:
- $\eta \ge 0$ is the damping rate (`MODAL_FILTER_DAMPING_RATE`, in $\mathrm{s}^{-1}$),
- $\mathbf{m}_e$ are the element **volume** mass entries $m_{i,j,e} = w_{i,j,e} / \kappa_{i,j,e}$ (including the radial factor $r$ and GLJ weights for `AXISYM`, but deliberately **excluding** $M_g$).

Because $\mathbf{D}_e = \eta \, \mathbf{H}_{2D}^T \, \mathrm{diag}(\mathbf{m}_e) \, \mathbf{H}_{2D}$ is symmetric positive semi-definite for any positive weights $\mathbf{m}_e$, the global dissipation satisfies

$$
\frac{dE}{dt} = -\dot{\boldsymbol{\chi}}^T \mathbf{D} \, \dot{\boldsymbol{\chi}} \le 0
$$

in the true $\mathbf{M}_V + \mathbf{M}_g$ energy norm. Excluding $M_g$ from $\mathbf{m}_e$ avoids stiffness amplification at surface nodes.

### Explicit Stability Bound and Limitations

For explicit Newmark time stepping, the damping rate must satisfy

$$
\eta \, \Delta t \, \lambda_{\max} < 2 \left[1 - \left(\frac{\Delta t}{\Delta t_{\mathrm{critical}}}\right)^2\right],
$$

where $\lambda_{\max} = \max_e \lambda_{\max}\!\left(\mathbf{M}_{V,e}^{-1} \mathbf{H}_{2D}^T \mathbf{M}_{V,e} \mathbf{H}_{2D}\right)$ is computed per damped element at startup (equal to $1.0$ on undeformed rectangular elements) and $\Delta t_{\mathrm{critical}} = 2 \, \Delta t_{\mathrm{suggested}}$ (since `check_grid()` computes `dt_suggested_glob` with `COURANT_SUGGESTED = 0.5`).

**Limitations**:
- Modal damping is dissipative and not time-reversible; `GRAVITY_MODAL_FILTER = .true.` is restricted to forward simulations (`SIMULATION_TYPE = 1`).
- It damps under-resolved high-order modes in the selected surface layers without altering the underlying mesh resolution.

---

## Current Code Implementation

### Configuration Parameters

In `DATA/Par_file`, the following parameters determine the modal filter:

| Parameter | Default | Description |
| :--- | :--- | :--- |
| `GRAVITY_MODAL_FILTER` | `.false.` | Enables/disables 2D Galerkin modal damping (`SIMULATION_TYPE = 1` only). |
| `MODAL_FILTER_DAMPING_RATE` | `0.0d0` | Damping rate $\eta$ in $\mathrm{s}^{-1}$ ($\ge 0$). |
| `MODAL_FILTER_NLAYERS` | `1` | Number of acoustic element layers below `acoustic_surface` ($\ge 1$). |
| `MODAL_FILTER_CUTOFF` | `-1` | 2D box cutoff $N_c$ (`-1` selects $N - 1$; otherwise $0 \le N_c < N$). |

The parameters are declared in `src/shared/shared_par.F90` and read/validated/broadcast in `src/shared/read_parameter_file.F90` under an `if (GRAVITY)` condition.


### Initialization, Element Selection, and Stability Guard

Called at the end of `prepare_mass_matrix_acoustic_gravity()`, `init_acoustic_gravity_modal_filter()` performs:

1. **Matrix construction & self-tests**: Builds `modal_hp_matrix_ac_gravity` (and `modal_hp_matrix_axis_ac_gravity` when `AXISYM = .true.`) in double precision and verifies constant/low-order polynomial annihilation, idempotence for $N_c = N - 1$, and $\lambda_e = 1.0$ under reference quadrature weights.
2. **Layer selection & MPI partitioning**: Runs a breadth-first walk of `MODAL_FILTER_NLAYERS` layers starting from `acoustic_surface`, excluding non-acoustic, CPML (`ispec_is_PML`), periodic-edge, and forced (`USE_ENFORCE_FIELDS`) elements. Selected elements are partitioned by `ispec_is_inner` into `iphase = 1` (outer) and `iphase = 2` (inner) contiguous ranges in `filter_elements_ac_gravity`.
3. **Volume masses & eigenvalue bound**: Stores exact volume masses `filter_mass_ac_gravity` (without $M_g$), computes $\lambda_e$ per element via a self-contained cyclic Jacobi eigensolver (`jacobi_max_eigenvalue`), reduces `max_lambda_e` across MPI ranks, logs the stability summary, warns if $\eta \Delta t > 0.5 \times \text{bound}$, and aborts if $\eta \Delta t \ge \text{bound}$.

### Time-Stepping Force Assembly

Inside `compute_forces_viscoacoustic_main()`, within `do iphase = 1, 2` (after `compute_forces_viscoacoustic` and `pml_boundary_acoustic`, before MPI force assembly and inverse-mass multiplication), `add_acoustic_gravity_modal_damping()` loops over the elements for `iphase` and accumulates $\mathbf{f}_e^{\mathrm{damp}}$ into `potential_dot_dot_acoustic`.

## Future work

Adding the damping force imposes an additional stability bound that depends on the time stepping scheme. Currently, the stability bound is assumed for Newmark schemes, but other time schemes have different stability regimes.

Furthermore, by adding this modal damping force we could/should modify the mass matrix similar to the Stacey case. This isn't done yet and remains as a future project.

Note however that in the Stacey case, the "damping" matrix $\mathbf{D}_{Stacey}$ is diagonal (nodal GLL boundary weights), so the correction $\mathbf{M} + \Delta t/2 \, \mathbf{D}_{Stacey}$ remains diagonal and is inverted trivially in `rmass_inverse_acoustic(iglob)`.

For modal damping however, the damping matrix  $\mathbf{D}_e = \eta \mathbf{H}_{2D}^T diag(\mathbf{m}_e) \mathbf{H}_{2D}$ is dense within each damped element ($\mathrm{NGLLX} \cdot \mathrm{NGLLZ} = 25 \times 25$ for degree 4) and couples neighboring elements in `MODAL_FILTER_NLAYERS` through shared GLL nodes. Diagonal mass lumping fails:
* Row-sum lumping of $\mathbf{D}_e$ is identically zero ($\mathbf{D}_e \mathbf{I} = 0$) because $\mathbf{H}_{2D}$ annihilates the constant mode ($k_x = k_z = 0$).
* Keeping only the diagonal entries $diag(\Delta t/2 \mathbf{D}_e$) in `rmass_inverse_acoustic` breaks the exact modal factorization (coupling resolved low-order modes with damped high-order modes) and does not eliminate off-diagonal instability for large $\eta \Delta t$.

A possible solution is use local Jacobi-PCG (Jacobi Preconditioned Conjugate Gradient) on damped DOFs: Because $\mathbf{D}$ is nonzero only on the GLL nodes belonging to `filter_elements_ac_gravity` (typically 1–2 surface element layers), the system ($\mathbf{M} + \Delta t/2 \, \mathbf{D}) \ddot{\chi}_{n+1} = \mathbf{r}$ decouples into:
* Undamped interior DOFs: $\ddot{\chi}_{n+1} = \mathbf{M}^{-1} \mathbf{r}$ (unchanged, diagonal `rmass_inverse_acoustic`).
* Damped surface-layer DOFs: A small symmetric positive-definite system $\mathbf{A}_{loc}\ddot{\chi}_{loc} = \mathbf{r}_{loc}$ where $\mathbf{A}_{loc} = \mathbf{M}_{loc} + \Delta t/2 \, \mathbf{D}_{loc}$, preconditioned by $\mathbf{M}_{loc}^{-1}$.

With $\mathbf{M}_{loc}^{-1}$ as preconditioner, the preconditioned operator $\mathbf{I} + \Delta t/2 \, \mathbf{M}_{loc}^{-1} \mathbf{D}_{loc}$ has eigenvalues in $[1,  1 + 1/2 \eta \Delta t \lambda_{max}]$, so a couple of PCG iterations might converge rapidly, restoring:
* Unconditional stability with respect to $\eta$ (removing the explicit $\eta \Delta t \lambda_{max} < 2(1 - (\Delta t/ \Delta t_{crit})^2)$ restriction for Newmark).
* Second-order time accuracy for the damping term (centered at $t_{n+1/2}$).

