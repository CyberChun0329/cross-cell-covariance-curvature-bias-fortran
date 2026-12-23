# Integer enclosures for the exact-moment estimators

`enclosures.f90` is a standalone Fortran 2018 program. Its module and main
program are in compilation order in this file. The compiler must provide
`selected_int_kind(38)` and at least 32-bit default integers. The program
reads no files, uses no floating-point arithmetic and requires no numerical
library. From the package root, the two builds can be checked independently.

```sh
mkdir -p build/cert
cd build/cert
gfortran -std=f2018 -O3 ../../cert/enclosures.f90 -o enclosures
./enclosures > bounds.txt
cp caps.dat optimized.dat
gfortran -std=f2018 -O0 -fcheck=all -ftrapv ../../cert/enclosures.f90 -o checked
./checked > checked.txt
cmp bounds.txt checked.txt
cmp optimized.dat caps.dat
```

A successful run ends with `PASS ENCLOSURES`. It writes one record to
`caps.dat` in the working directory. The two fields are the refined OLS
and Q upper bounds in the units of the Section 5.1.5 decision threshold,
each rounded **up** to a multiple of $10^{-12}$. The expected record is
`1.44361963E-04 1.48210728E-04`. The fields are formatted from integers.
Downstream floating-point calculations of standard deviations and confidence
intervals have separate numerical errors.

Both grids use the domain $[-1,1]\times[-1/2,1/2]$, observation
$(1/2,0,1/2)$, $t_p=10$ and $F=8$. The bias statements assume the mathematical
weights with exact moments and centred additive, profile-independent noise.
They place no bounds on errors made when computing the weights in floating
point. The 1,024-site results are two upper bounds. Their order does not
determine the ordering of the actual worst biases.

## Kernel arithmetic

Write $R^2=r^2/d^2$ with integer $r^2$, $q=R^2/40$ and
$D_j=j!(2j+1)(2j+3)$. The code checks $1/160\le q\le11/160$ at every
evaluation. The alternating series in Appendix B.7 gives

$$
 K=\frac{1/R-c\,S(q)}{8\pi},\qquad
 c=\frac{2}{\sqrt{10\pi}},\qquad
 S(q)=\sum_{j\ge0}\frac{(-q)^j}{D_j}.
$$

* Machin's formula uses $16\arctan(1/5)-4\arctan(1/239)$. At scale
  $10^{24}$, the odd and preceding even partial sums ending at indices
  $17,16$ and $5,4$ enclose the two angles. The code rounds each summand
  outwards. The resulting interval for $\pi$ at scale $U=10^{18}$ is
  $[3141592653589793238,3141592653589793239]/U$.
* Integer Newton iteration gives $k=\lfloor\sqrt{w}\rfloor$, with a final
  check $k^2\le w<(k+1)^2$. Flooring a positive radicand before the integer
  square root leaves this result unchanged. The radicands for $1/R$ and
  $c$ are $U^2d^2/r^2$ and $4U^3/(10p)$, where $p$ is the opposite
  endpoint for $U\pi$. We compute
  $\lfloor ab/d\rfloor=\lfloor a/d\rfloor b+\lfloor(a\bmod d)b/d\rfloor$
  to avoid the large products. This gives
  $c\in[356824823230554222,356824823230554223]/U$.
* For the 28,800 sites, the kernel lattice uses $U=10^{18}$ in place of
  $10^{28}$ so every operation fits a native signed integer. An interval
  Horner evaluation starts with the coefficient interval $[0,1/D_{13}]$
  and applies $s\leftarrow1/D_j-qs$ for $j=12,\ldots,0$, rounding
  outwards at each step. It contains both partial sums through indices 12
  and 13. The interval narrows sufficiently to preserve all reported bias
  digits. The last displayed digits of intermediate sums can widen.
* For the 1,024 sites and the OLS subdivisions the scale is $S_0=10^9$.
  The code rounds the constants outwards to this lattice and verifies
  $10p_1c_0^2<4S_0^3<10p_0c_1^2$ for the scaled endpoints. For
  $A=\sum_{j=0}^4\lfloor S_0(-q)^j/D_j\rfloor$, the series interval is
  $[A-1,A+5]/S_0$. The signed fifth-order term floors to $-1$ because
  $0<S_0(11/160)^5/D_5<1$. This checked inequality avoids forming fifth
  powers of the physical squared-radius numerators. Each final kernel
  interval is checked to have width at most $4/S_0$, then widened to
  exactly that width while keeping its lower endpoint.
* All interval divisions use positive denominators. The signed ceiling
  increments Fortran's truncating quotient only for a positive remainder.
  The floor is the negative of the ceiling applied to the negative numerator.
  Positivity is checked before pairing the lower kernel numerator with the
  upper denominator and vice versa.

## Site rectangles and the 28,800-site separation

For the two site grids, the lattice denominator $d$ and half-width numerators
are $(240,1,1)$ and $(64,1,2)$. The nearest and farthest squared radii on
each rectangle are checked against all four corners. Radial decrease gives
the minimum, maximum and the two deviations from the centre. The larger
deviation bounds $\rho_j$. Each row and column has a zero at both ends.
Intervals for successive absolute differences give the total variation and
are checked against twice the single peak. The code also verifies the
midpoint integrals in units of $1/(6\cdot4^3)$, the outer secant reuse
and the axial and transverse distance bounds.

In units of $1/(48d^2)$, the sum of the Taylor and gradient error
coefficients is $48d^2(S_2/24+s_xs_y/16+S_2/8)$. The program checks
this sum against 76 for $d=240$ and 184 for $d=64$. The common denominators
below reduce these coefficients to $76/4=19$ and $184/2=92$, respectively.

Write $K_\Sigma$, $K_{\min,\Sigma}$, $\rho_\Sigma$, $T_x$, $T_y$ for the
integer sums, each scaled by the kernel lattice. For square sites of
spacing $s=1/120$, a common denominator in units of $10^{-6}$ is
$D=48\,(14400)^2U/(8\cdot10^6)$. Substitution in (B.12) and (B.13)
gives the numerators $3K_{\min,\Sigma}$ and
$3K_\Sigma+19\rho_\Sigma+3(T_x+T_y)$.

For the quadratic witness, the program checks orthogonality of
$P=u^2+v^2-5/2$ to $1,u,v,uv$ at the $4\times4$ sites. With integer
coordinates $(2u,2v)$ it computes the exact rectangle mean
$h=12\overline P=12P(u,v)+2$ and $b=12\max|P|$. The absolute-bias
endpoints have numerators $2\sum_j(h_j K_j\mp b_j\rho_j)$ with the same
denominator $D$. Interval arithmetic retains the signs of the coefficients.
The final checks use integer cross-products against the manuscript bounds.

| Quantity in $10^{-6}$ units | Outward enclosure |
| --- | --- |
| Lower endpoint of (B.13) | [3.0950440067256, 3.0950440067257] |
| Upper endpoint of (B.13) | [3.3028476798429, 3.3028476798430] |
| Absolute bias of the OLS witness | [3.7439277286712, 4.5471581632165] |

On the rectangular 1,024-site design, $s_x=1/32$ and $s_y=1/16$.
Substitution in (B.12) gives the Q bound with numerator
$15K_\Sigma+92\rho_\Sigma+9T_x+18T_y$ and denominator $64\cdot98304S_0$.
Its upper endpoint is $116557658831/786432000000000$.

## OLS on 1,024 sites

The $16\times4$ regression cells have $h_x=1/8$, $h_y=1/4$. The integers
$n=64,96$ count subdivisions **within** each cell along each axis.
The four regression sites on a unit axis are $a_i=(2i-1)/8$. For
$\zeta_i=2a_i-1$, let
$L_i(s)=[1+(2s-1)\zeta_i/(5/16)]/4$ and
$Pg(s)=\sum_i L_i(s)g(a_i)$. The program verifies affine reproduction
and $\sum_i|L_i|\le1.7$ on the knots. Convexity extends the latter bound
across the interval.

The decomposition $I-P_xP_y=(I-P_x)+P_x(I-P_y)$ gives two one-dimensional
weighted residual integrals. For weight $k$, the Peano kernel is

$$
 p_k(t)=\int_0^1 k(s)\left[(s-t)_+-\sum_i L_i(s)(a_i-t)_+\right]ds.
$$

The integral Taylor remainder bounds each residual by $Fh_u^2\int|p_k|$.
For the first term use $k=\widetilde K(\cdot,v)$ and integrate over $v$.
For the second term sum the four bounds with
$k_i(v)=\int_0^1\widetilde K(s,v)L_i(s)\,ds$. Here $\widetilde K$ is
the bilinear interpolant of the lower nodal kernel values $Z/S_0$.

Let $\phi_j$ be the linear hats at $j/n$. Their mass matrix has integer
diagonal $2,4,\ldots,4,2$, off-diagonal 1 and denominator $6n$.
Every hinge breakpoint falls on this mesh. The matrices computed by
`matrices` satisfy

$$
 \frac{C_{ik}}{D_C}=\int_0^1L_i\phi_k,\quad D_C=120n^2,\qquad
 \frac{B_{jk}}{D_B}=p_{\phi_k}(j/n),\quad D_B=120n^3 .
$$

On each open subinterval $p_k''=k$. The linear interpolation error is at
most $\|k\|_\infty/(8n^2)$. Integrating the absolute value of the linear
interpolant is bounded by the trapezoid sum. The dependence of the first
Peano expression on $v$ is piecewise linear, so a second trapezoid bound
applies directly. With $w=(1,2,\ldots,2,1)^T$, sum the following integer
quantities over all 64 cells, taking absolute values entrywise.

$$
 A_x=\sum w^T|BZ|w,\quad Z_* = \sum\max Z,\qquad
 V=CZ,\quad A_y=\sum\mathbf1^T|VB^T|w,\quad V_*=\sum\sum_i\max_s|V_{is}|.
$$

For the replacement error, $S(q)=\tfrac12\int_0^1(1-w^2)e^{-qw^2}dw$
implies $|S_{uu}|\le(1/20+1.5^2/400)/3$ in either physical coordinate.
Together with $|(1/R)_{uu}|\le2/R^3\le16$ this gives $|K_{uu}|<1$.
The kernel error is at most
$\epsilon_K=4/S_0+(h_x^2+h_y^2)/(8n^2)$. Subtracting the centre affine
Taylor polynomial gives a residual norm at most
$(1+1.7^2)F(h_x+h_y)^2/8$ using the mixed derivative bound as well.
The area is 2. Multiplying these three factors gives the replacement term.

After including $Fh_xh_y$ and the axial scales, a common denominator is
$D=2048n^2D_CD_BS_0$. Its three numerators are

$$
 N_x=(2A_x+D_BZ_*)D_C,\quad
 N_y=4(4nA_y+D_BV_*),\quad
 N_K=(5S_0+2048n^2)3501(D_CD_B/800).
$$

The code checks exact divisibility by 800. It rounds the sum once for the
final cap. Entries below are upward ceilings in units of $10^{-12}$.

| $n$ | x | y | Replacement | Total |
| --- | ---: | ---: | ---: | ---: |
| 64 | 29644287 | 115171814 | 2612825 | 147428925 |
| 96 | 29309369 | 113888907 | 1163687 | 144361963 |

The reduced rational upper bounds are
$9118114704133337617/61847529062400000000000$ and
$67800270182360650243/469654673817600000000000$, respectively.
Each is compared directly to $1/5000$ before the rounded caps are written.

## Integer range audit

These estimates cover the fixed inputs above. The code rejects other
kernel denominators and subdivision counts. They would require a new range
audit. All bounds below are on magnitudes.

* The largest arctangent denominator is below $2\cdot10^{27}$.
  For the root of $c$, the potentially largest remainder product is below
  $10(\pi U+1)U<3.2\cdot10^{37}$. The inverse-radius radicand is at most
  $4U^2$, so both final square tests are below $4.1\cdot10^{36}$.
  Each Horner coefficient is at most $U/3+1$ and $q\le11/160$, so every
  intermediate interval has magnitude below $U$. Kernel division numerators
  are below $3U^2$.
* For the coarser scale, $r^2\le11\cdot768^2/4=1622016$.
  Through degree four, $S_0(r^2)^j<7\cdot10^{33}$ and
  $(40d^2)^j D_j<10^{33}$. The fifth-order comparison uses only small
  powers of 11 and 160.
* Site kernels are below $1/10$ and the witness factors are at most 66.
  With 28,800 sites, the bias sums and all manuscript cross-products are
  below $10^{30}$. The displayed grid intervals divide by denominators
  already divisible by $10^{13}$.
* For $n\le96$, the integer $L$ entries are bounded by $17n$, their row
  absolute sums by $34n$, and each mass column sum by 6. Thus
  $|C_{ik}|\le102n<10^4$ and
  $|B_{jk}|\le(120+204)n^2<3\cdot10^6$.
  Using $Z<10^8$ and at most 97 summands per dot product gives
  $|V|<10^{14}$, $|BZ|<3\cdot10^{16}$ and $|VB^T|<3\cdot10^{22}$.
  These estimates also cover matrix product partial sums.
* With $\sum w_i=2n$, the 64 cells give $A_x<8\cdot10^{22}$ and
  $A_y<1.5\cdot10^{27}$. Also $Z_*<64\cdot10^8$ and
  $V_*<256\cdot10^{14}$. Both the combined numerator and denominator
  are below $3\cdot10^{30}$. Dividing out $S_0$ from the denominator
  before forming the ceiling leaves only a factor of 1000 in the numerator.
  The strict cap test multiplies by 5000. All such products are below
  $2\cdot10^{34}$.
* The unscaled geometry, indices and default-integer factors are small.
  In particular $2048n^2\le18874368$. All large powers, matrix entries,
  sums, endpoint products and divisions use the wide integer kind.

The analytical ranges keep the computation below $10^{38}$. Compiler
runtime checks and agreement between the two builds provide additional
implementation checks.
