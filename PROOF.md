# A counterexample to the area bound for conformal horizon spin

## Theorem

There is a smooth four-dimensional spacetime with zero cosmological constant and matter satisfying the dominant energy condition, containing a spacelike hypersurface foliated by closed marginally outer trapped spheres, with a leaf $S$ such that

* the inward future null expansion is negative and the outward null expansion has nonnegative first variation along an outward spacelike normal,
* the induced metric admits no nontrivial circle of isometries, and
* for Korzyński's spin in the divergence-free gauge,
  $$
  A\le 196\pi,\qquad 8\pi J_K\ge 16384\pi .
  $$

In particular the proposed inequality fails. Only quasilocal hypotheses are used. The spacetime will be an open neighborhood of the leaf, with no asymptotic conditions.

The idea is to concentrate the conformal factor near both poles. A rotation about a transverse axis then pairs strongly with the normal connection. Antipodal symmetry forces every boost integral to vanish. We first give a spacetime construction that turns a pointwise curvature estimate into the required energy and expansion conditions.

## 1. Realizing surface data

Let $q$ be a smooth metric on a two-sphere with Gauss curvature $K$, and let $\omega$ be a smooth one-form with $\operatorname{div}_q\omega=0$. Suppose
$$
K>|\omega|_q^2. \tag{1}
$$
On a product of the sphere with a short interval about $r=0$, put $f=1+r$ and define a metric $h$ and a symmetric tensor $P$ by
$$
h=dr^2+f^2q,\qquad
P_{rr}=0,\quad P_{rA}=f^{-2}\omega_A,\quad P_{AB}=-f q_{AB}.
$$
Capital indices are tangent to the sphere. Extend to a spacetime with future unit normal $n=\partial_t$ by setting
$$
g=-dt^2+h(t),\qquad h(t)=h+2tP+t^2 B. \tag{2}
$$
The smooth spatial tensor $B$ will be fixed below. At $t=0$ our convention gives $P_{ij}=g(\nabla_i n,\partial_j)$.

### Einstein tensor and matter

Use the Ricci sign for which a unit round sphere has positive curvature. Denote the Einstein tensor by $G$. At $t=0$, with $D$ the connection of $h$,
$$
G_{tt}=\tfrac12(R_h+(\operatorname{tr}_hP)^2-|P|_h^2),
\qquad G_{ti}=D^jP_{ji}-D_i\operatorname{tr}_hP. \tag{3}
$$
Indeed write $P(t)=\partial_t h(t)/2$. The extra Christoffel symbols beyond the spatial ones are $\Gamma^t_{ij}=P(t)_{ij}$ and $\Gamma^i_{tj}=h(t)^{ik}P(t)_{kj}$. Substitution into the Ricci contraction gives at zero
$$
\begin{aligned}
\operatorname{Ric}_{tt}&=-\operatorname{tr}_h B+|P|_h^2,\\
\operatorname{Ric}_{ti}&=D^jP_{ji}-D_i\operatorname{tr}_h P,\\
\operatorname{Ric}_{ij}&=\operatorname{Ric}(h)_{ij}+B_{ij}
       +(\operatorname{tr}_h P)P_{ij}-2P_{ik}P^k{}_j .
\end{aligned}
$$
Taking the Lorentzian trace proves (3). In particular if $E$ is the spatial block of $G$ at zero computed with $B=0$, the general block is $E+B-(\operatorname{tr}_hB)h$. Set
$$
B=-E+\tfrac12(\operatorname{tr}_h E)h.
$$
In three spatial dimensions this makes the entire spatial block zero.

For $h$ the additional Christoffel symbols beyond those of $q$ are $\Gamma^r_{AB}=-f q_{AB}$ and $\Gamma^A_{rB}=f^{-1}\delta^A_B$. Thus the radial sectional curvatures vanish and the tangential one is $(K-1)/f^2$. Moreover
$$
\operatorname{tr}_hP=-2/f,\qquad
|P|_h^2=2/f^2+2f^{-6}|\omega|_q^2 .
$$
The radial divergence component is $f^{-4}\operatorname{div}_q\omega+2/f^2$. In the angular components $D_rP_{rA}=-3f^{-3}\omega_A$ cancels $h^{BC}D_BP_{CA}=3f^{-3}\omega_A$. Hence $D^jP_{ji}=D_i\operatorname{tr}_hP$, and (3) gives on the slice
$$
G=\rho\,dt\otimes dt,\qquad
\rho=K/f^2-|\omega|_q^2/f^6.
$$
At $r=0$ the time component is strictly positive by (1). Shrink the radial interval to have positive $\rho$ on its compact closure. For small enough $|t|$ the spatial metric stays positive definite and the dominant energy condition holds throughout the resulting open product. Indeed every nonzero future causal vector can be normalized to $dt(V)=1$, so $V=n+v$ with $|v|_{h(t)}\le1$. At zero, $-G^\sharp(V)=\rho n$ is strictly future timelike uniformly for these vectors. Compactness and continuity preserve that property for sufficiently small $|t|$.

Take $\Lambda=0$ and $T=G/(8\pi)$ on this spacetime. This is a smooth stress tensor satisfying Einstein's equations, the dominant energy condition just checked, and covariant conservation by the contracted Bianchi identity. No matter equation of state is required.

### The marginally trapped tube

On each leaf $t=0$, $r$ constant, take $m=\partial_r$ outward, $\ell=n+m$ and $k=(n-m)/2$. These are future null normals with $g(\ell,k)=-1$. The second form in direction $m$ is $f q_{AB}$, while the one in direction $n$ is $-f q_{AB}$. Thus
$$
\theta_\ell=0,\qquad \theta_k=-2/f<0 .
$$
The outward spacelike deformation along $m=\ell/2-k$ has $\delta_m\theta_\ell=0$ because it moves through these very leaves. This is the required nonnegative first variation. In fact $\delta_{-k}\theta_\ell=\rho/2>0$ as well. To see this, vary along the affinely parametrized normal null geodesics with initial tangent $\ell$. The outgoing second form is zero initially. For transported tangent vectors $X$ with $[\ell,X]=0$, the identity $\nabla_\ell\nabla_X\ell=R(\ell,X)\ell$ gives, after tangential trace at the leaf, $\delta_\ell\theta_\ell=-\operatorname{Ric}(\ell,\ell)=-\rho$. Terms quadratic in the second form vanish. The first variation is linear in the variation field and rescaling the outgoing normal during the variation contributes a multiple of the initial zero expansion. The claim follows from $m=\ell/2-k$.

Finally the connection in this frame is
$$
-g(k,\nabla_A\ell)=g(m,\nabla_A n)=f^{-2}\omega_A .
$$
Consequently on $S=\{t=r=0\}$ the induced data are exactly $q,\omega$ in the divergence-free gauge.

## 2. A metric and a co-closed one-form

Let $\sigma$ be the unit sphere metric in $\mathbb R^3$, $p=(x,y,z)$ the position vector, and take
$$
\varepsilon=2^{-24},\quad s=\varepsilon^2,\quad \lambda=1+s/4,
\quad F=\lambda x^2+y^2,\quad H=s+F,\quad Q=\lambda^2x^2+y^2 .
$$
Define
$$
q=H^{-1}\sigma,\qquad
\psi=\frac{\varepsilon x}{8H},\qquad \omega=*_\sigma d\psi .
$$
These data are smooth since $H\ge s>0$. Use the outward orientation. The star on one-forms is unchanged by conformal scaling in dimension two, hence $*_q\omega=-d\psi$, which implies $\operatorname{div}_q\omega=0$.

Gradients and the Laplacian $\Delta=\operatorname{div}\nabla$ below are round. Each direction cosine $x_i$ has gradient $e_i-x_i p$ and Laplacian $-2x_i$. In particular
$$
\Delta H=2(\lambda+1)-6F,\qquad |\nabla H|^2=4(Q-F^2).
$$
For $q=e^{2u}\sigma$ the curvature is $e^{-2u}(1-\Delta u)$, as follows by taking the Ricci trace of the connection change
$\delta^i_j u_k+\delta^i_k u_j-\sigma_{jk}u^i$. Here $u=-\frac12\log H$, so
$$
K=H+\tfrac12\Delta H-\frac{|\nabla H|^2}{2H}
  =s+\lambda+1-\frac{2(sF+Q)}H . \tag{4}
$$
In particular
$$
HK=s^2+s(\lambda+1-F)+(\lambda-1)(y^2-\lambda x^2)
\ \ge\ s-\tfrac54(s/4)=\tfrac{11}{16}s ,
$$
since $F\le\lambda\le5/4$.

The spherical gradient of $x/H$ is the tangential projection of $H^{-2}(H e_x-2x(\lambda x,y,0))$. The squared norm of the numerator before projection is
$$
H^2-4x^2(\lambda H-Q)\le H^2,\qquad
\lambda H-Q=\lambda s+(\lambda-1)y^2 .
$$
It follows that
$$
|\omega|_q^2=H|d\psi|_\sigma^2\le \frac{s}{64H}<K.
$$
This proves (1).

There is no axial isometry. At the north pole use $x,y$ as coordinates. Formula (4) has vanishing gradient there and Hessian with diagonal entries
$-4\lambda(s+\lambda)/s$ and $-4(s+1)/s$, with zero mixed entry. Both are negative and distinct, and $q$ there is a scalar multiple of the Euclidean metric. The pole is thus an isolated critical point of curvature. A connected circle of isometries must fix it, then preserve each of the two distinct Hessian eigenlines. Its orthogonal derivative is therefore the identity by connectedness. An isometry fixing a point with identity derivative fixes the geodesics from that point and hence the connected sphere. This excludes a nontrivial circle.

## 3. Spin and area

Use the round generators $R_i=e_i\times p$ and $B_i=\nabla x_i$, and the **physical** area density $dA=H^{-1}d\sigma$. In the divergence-free gauge the prescription is
$$
r_i=-\frac{1}{8\pi}\int_S\omega(R_i)\,dA,\qquad
b_i=-\frac{1}{8\pi}\int_S\omega(B_i)\,dA,
$$
$$
D=|\mathbf r|^2-|\mathbf b|^2,\qquad C=\mathbf r\cdot\mathbf b,\qquad
J_K=\sqrt{\frac{D+\sqrt{D^2+4C^2}}{2}} .
$$
Under the antipodal map the star changes sign, $\psi$ changes sign, and $\omega$ is invariant. Each boost is carried to its negative at the image point. Thus $\mathbf b=0$. Rotation through $\pi$ about the $x$ axis preserves $q,\omega$ and reverses the other two rotation generators, so $r_y=r_z=0$. The formula reduces to $J_K=|r_x|$.

With the chosen orientation $\omega^\sharp_\sigma=p\times\nabla\psi$ and $R_x=-p\times\nabla x$. Integration by parts on the closed sphere gives
$$
\begin{aligned}
\int_S\omega(R_x)\,dA
 &= -\int_{S^2}H^{-1}\langle\nabla\psi,\nabla x\rangle\,d\sigma\\
 &= \int_{S^2}\psi\,\operatorname{div}(H^{-1}\nabla x)\,d\sigma,\\
\operatorname{div}(H^{-1}\nabla x)
 &= -2x/H-2x(\lambda-F)/H^2=-2x(s+\lambda)/H^2 .
\end{aligned}
$$
In particular the full integral has a fixed sign after integration by parts, and the factor in the spin definition gives
$$
8\pi J_K=\frac{\varepsilon(s+\lambda)}4\int_{S^2}\frac{x^2}{H^3}\,d\sigma . \tag{5}
$$

Write $x=\sqrt{1-z^2}\cos\phi$ so that the round area density is $d\phi\,dz$. Restrict (5) to the strip $1-s\le z\le1-s/2$. There
$s/2\le 1-z^2\le 2s$ and $H\le s+2\lambda s\le4s$. The integral of $x^2$ on the strip is $\pi\int_{1-s}^{1-s/2}(1-z^2)\,dz\ge\pi s^2/4$. Therefore
$$
8\pi J_K\ge \frac{\varepsilon}4\,\frac{\pi s^2}{4(4s)^3}
=\frac{\pi}{1024\varepsilon}=16384\pi .
$$
In contrast, $H\ge s+1-z^2\ge s+1-|z|$ yields
$$
A\le 4\pi\int_0^1\frac{du}{s+u}\le 4\pi(1+48)=196\pi .
$$
Indeed $[0,s]$ contributes at most one, as does each of the 48 intervals $[2^j s,2^{j+1}s]$ for $0\le j<48$. This proves the two estimates on the same horizon section and gives the claimed counterexample. $\square$

**Consequence.** The ratio $8\pi J_K/A$ is unbounded in this class. In fact the same construction with $\varepsilon=2^{-N}$ for any positive integer $N$ uses only $0<s\le1$ up to the numerical evaluations. There are then $2N$ dyadic intervals after the initial interval, so
$$
\frac{8\pi J_K}{A}\ \ge\ \frac{2^N}{4096(1+2N)} .
$$
Each member has a smooth spacetime neighborhood of its own.
