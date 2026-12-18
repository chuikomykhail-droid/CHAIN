# Finite element method

The chain is $N$ two-node elements: straight segments of fixed length $\ell = L/N$.
Segment $n$ joins nodes $n$ and $n+1$ and carries one tension $T_n$.

## Equations

Each segment keeps its length:

```math
f_{L_n}(Z) = \frac{|\mathbf r_{n+1}-\mathbf r_n|^2-\ell^2}{2\ell} = 0
```

Each node is in balance, two equations $\mathbf f_n = (f_{x_n}, f_{y_n})$:

```math
\begin{aligned}
\mathbf f_n(Z) ={}& \frac{\rho\ell}{6}\,(\mathbf a_{n-1}+4\mathbf a_n+\mathbf a_{n+1})
+ \frac{T_{n-1}}{\ell}(\mathbf r_n-\mathbf r_{n-1}) - \frac{T_n}{\ell}(\mathbf r_{n+1}-\mathbf r_n) + \rho\ell g\,\mathbf e_y \\
&- \frac{\gamma\ell}{6}\,(\mathbf v_{n-1}+4\mathbf v_n+\mathbf v_{n+1})
- \frac{\rho\nu}{\ell}\,(\mathbf v_{n-1}-2\mathbf v_n+\mathbf v_{n+1}) = 0
\end{aligned}
```

The unknowns are $Z = (x_0, y_0, T_0, x_1, y_1, T_1, \dots, x_N, y_N)$. Velocities and
accelerations follow from the positions by implicit Euler:

```math
\mathbf v = \frac{\mathbf r-\mathbf r^{\text{old}}}{\Delta t}, \qquad
\mathbf a = \frac{\mathbf r-\mathbf r^{\text{old}}-\Delta t\,\mathbf v^{\text{old}}}{\Delta t^2}
```

The initial shape is the same system with $\mathbf v = \mathbf a = 0$.

## Newton iterations

```math
J(Z_j)\,\delta_{j+1} = -f(Z_j), \qquad Z_{j+1} = Z_j + \delta_{j+1}, \qquad
J = \begin{pmatrix} \nabla f_{x_0} \\ \nabla f_{y_0} \\ \nabla f_{L_0} \\ \nabla f_{x_1} \\ \vdots \end{pmatrix}
```

## Element matrices

$J$ and $f$ are built element by element. Below $I$ is the $2\times2$ identity and
$\mathbf d = \mathbf r_{n+1}-\mathbf r_n$; rows and columns go over $(\mathbf r_n, \mathbf r_{n+1})$.

Mass:

```math
M = \frac{\rho\ell}{6}\begin{pmatrix} 2I & I \\ I & 2I \end{pmatrix}
```

Constraint gradient, which also gives the internal force $T_n G$:

```math
G = \begin{pmatrix} G_1 \\ G_2 \end{pmatrix} = \frac{1}{\ell}\begin{pmatrix} -\mathbf d \\ \mathbf d \end{pmatrix}
```

Geometric stiffness, the derivative of $T_n G$ with respect to the positions:

```math
K_G = \frac{T_n}{\ell}\begin{pmatrix} I & -I \\ -I & I \end{pmatrix}
```

Air drag ($\gamma < 0$) and viscosity:

```math
C_\gamma = -\frac{\gamma\ell}{6}\begin{pmatrix} 2I & I \\ I & 2I \end{pmatrix}, \qquad
C_\nu = \frac{\rho\nu}{\ell}\begin{pmatrix} I & -I \\ -I & I \end{pmatrix}
```

Together they give the derivative of the nodal forces with respect to the positions:

```math
S = \begin{pmatrix} S_{11} & S_{12} \\ S_{21} & S_{22} \end{pmatrix}
= \frac{1}{\Delta t^2}M + \frac{1}{\Delta t}(C_\gamma + C_\nu) + K_G
```

The element Jacobian ($5\times5$) and residual, in the order $(\mathbf r_n, T_n, \mathbf r_{n+1})$:

```math
J^e_n = \begin{pmatrix} S_{11} & G_1 & S_{12} \\ G_1^T & 0 & G_2^T \\ S_{21} & G_2 & S_{22} \end{pmatrix}, \qquad
F^e_n = \begin{pmatrix} p_1 \\ f_{L_n} \\ p_2 \end{pmatrix}
```

```math
\begin{pmatrix} p_1 \\ p_2 \end{pmatrix} =
M\begin{pmatrix} \mathbf a_n \\ \mathbf a_{n+1} \end{pmatrix}
+ (C_\gamma + C_\nu)\begin{pmatrix} \mathbf v_n \\ \mathbf v_{n+1} \end{pmatrix}
+ T_n G + \frac{\rho\ell g}{2}\begin{pmatrix} \mathbf e_y \\ \mathbf e_y \end{pmatrix}
```

## Assembly

Neighbouring elements share a node, so their $5\times5$ squares overlap along the
diagonal by $2\times2$, where they add up (the superscript is the element number):

```math
J = \begin{pmatrix}
S_{11}^0 & G_1^0 & S_{12}^0 & & \\
G_1^{0T} & 0 & G_2^{0T} & & \\
S_{21}^0 & G_2^0 & S_{22}^0 + S_{11}^1 & G_1^1 & S_{12}^1 \\
 & & G_1^{1T} & 0 & G_2^{1T} \\
 & & S_{21}^1 & G_2^1 & S_{22}^1 + \dots
\end{pmatrix}, \qquad
f = \begin{pmatrix} p_1^0 \\ f_{L_0} \\ p_2^0 + p_1^1 \\ f_{L_1} \\ p_2^1 + \dots \end{pmatrix}
```

Node 0 is pinned, so its rows and columns drop out. Grouping the rest as
$z_n = (T_n, x_{n+1}, y_{n+1})$ gives $3\times3$ blocks:

```math
\begin{pmatrix}
B_0 & C_0 & & \\
A_1 & B_1 & C_1 & \\
 & \ddots & \ddots & \ddots \\
 & & A_{N-1} & B_{N-1}
\end{pmatrix}
\begin{pmatrix} \delta z_0 \\ \delta z_1 \\ \vdots \\ \delta z_{N-1} \end{pmatrix}
= -\begin{pmatrix} F_0 \\ F_1 \\ \vdots \\ F_{N-1} \end{pmatrix}
```

```math
A_n = \begin{pmatrix} 0 & G_1^{nT} \\ 0 & S_{21}^n \end{pmatrix}, \quad
B_n = \begin{pmatrix} 0 & G_2^{nT} \\ G_2^n & S_{22}^n + S_{11}^{n+1} \end{pmatrix}, \quad
C_n = \begin{pmatrix} 0 & 0 \\ G_1^{n+1} & S_{12}^{n+1} \end{pmatrix}, \quad
F_n = \begin{pmatrix} f_{L_n} \\ p_2^n + p_1^{n+1} \end{pmatrix}
```

The position of B is prescribed: the last two equations are replaced by $\delta\mathbf r_N = 0$.

The system is block tridiagonal and is solved by the block Thomas algorithm in $O(N)$.

The code is in [chainElement.cpp](../src/FEM/chainElement.cpp) (element) and
[chainSolver.cpp](../src/FEM/chainSolver.cpp) (assembly, Newton). For now FEM works
in the $xy$ plane and needs end B pinned or driven, not free.
