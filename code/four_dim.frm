* Four-dimensional route, no dimensional regularisation: subtracted integrands of IIc (form of Karplus-Kroll Eq. 42)
* and of IId, projected on F2(0). m = 1, common factor (alpha/4pi)^2.
*
* IIc. Inner vertex with Feynman parameters x1 = u v (line p1-k) and x2 = u (1-v) (line p1):  l -> l + u p1 - x1 k,
*   Delta  = u^2 + 2 x1 (1-u) p1.k - x1 (1-x1) k^2 + lambda^2 (1-u)      (Lambda'^2 of Karplus and Kroll)
*   Delta0 = u^2 + lambda^2 (1-u)                                         (Lambda_0^2)
*   V_al - L g_al = int u du dv { -2 ln(Delta/Delta0) g_al - N_al/Delta + 4(1-u-u^2/2)/Delta0 g_al }
*   LG = ln(Delta/Delta0), RD = 1/Delta; to first order in q: Delta -> Delta - x1 (1-u) q.k
*
* IId. Self-energy with parameter u for the electron line, r = p1-k, D = r^2-1:
*   Delta  = u - u(1-u) r^2 + lambda^2 (1-u),   Delta0 = u^2 + lambda^2 (1-u)
*   Sigma_ren = - int du { (4-2(1-u) rslash) ln(Delta/Delta0) + (rslash-1) 4u(1-u^2)/Delta0 }
*   ID = 1/D; to first order in q: Delta -> Delta - u(1-u) q.k
#-
Off statistics;
Symbols x(:1), x1, u, LG, RD, ID, kk, pk;
Vectors p, q, k, p1, p2;
Indices mu, nu, al, be, a;
Tensor T;
.global
#define A2 "(g_(1,p2)-g_(1,k)+gi_(1))"
#define A1 "(g_(1,p1)-g_(1,k)+gi_(1))"
#define INNER "(g_(1,be)*((1-u)*g_(1,p1)-(1-x1)*g_(1,k)+gi_(1))*g_(1,al)*((1-u)*g_(1,p1)+x1*g_(1,k)+gi_(1))*g_(1,be))"
#define DV "(-x1*(1-u)*q.k)"
#define DS "(-u*(1-u)*q.k)"

* 1) on-shell value (k = 0) of the inner numerator: ONSHELL/NORM must equal 4(1-u-u^2/2)
Local ONSHELL = (g_(1,p)+gi_(1))*g_(1,be)*((1-u)*g_(1,p)+gi_(1))*g_(1,al)*((1-u)*g_(1,p)+gi_(1))*g_(1,be)*(g_(1,p)+gi_(1))*p(al);
Local NORM = (g_(1,p)+gi_(1))*g_(1,al)*(g_(1,p)+gi_(1))*p(al);
trace4,1;
id p.p = 1;
Print;
.sort
Drop;
.sort

* 2) integrands. Prefactors: one loop and IIc 1/(k^2 D^2), IId 1/(k^2 D^3), with D = k^2-2p.k
#define S0 "`A2'*g_(1,mu)*`A1'*g_(1,al)"
#define SC "`A2'*g_(1,mu)*`A1'*(-2*(LG+x*`DV'*RD)*g_(1,al)-(RD-x*`DV'*RD^2)*`INNER')"
#define SD "`A2'*g_(1,mu)*`A1'*(-(4-2*(1-u)*(g_(1,p1)-g_(1,k)))*(LG+x*`DS'*RD))*`A1'*g_(1,al)*(1-x*q.k*ID)"
#do F = {0,C,D}
Local [G`F'] = (g_(1,nu)*g_(1,mu)-g_(1,mu)*g_(1,nu))*(g_(1,p2)+gi_(1))*g_(1,al)*`S`F''*(g_(1,p1)+gi_(1));
Local [V`F'] = p(mu)*(g_(1,p2)+gi_(1))*g_(1,al)*`S`F''*(g_(1,p1)+gi_(1));
#enddo
id p1 = p - x*q/2;
id p2 = p + x*q/2;
.sort
if ( expression([G0]) || expression([GC]) || expression([GD]) );
  if ( count(x,1) != 1 ) discard;
else;
  if ( count(x,1) != 0 ) discard;
endif;
.sort
trace4,1;
id p.p = 1;
id p.q = 0;
.sort
id x = 1;
if ( expression([G0]) || expression([GC]) || expression([GD]) );
  totensor q,T;
  id T(a?) = d_(a,nu) - p(a)*p(nu);
endif;
id p.p = 1;
id k.k = kk;
id p.k = pk;
.sort
Drop;
#do F = {0,C,D}
Local F2`F' = -([G`F']/24 + 3*[V`F']/8)/2;
#enddo
.sort
Format C;
Format 200;
#write <data/four_dim.txt> "ONELOOP = %e", F20
#write <data/four_dim.txt> "IIC = %e", F2C
#write <data/four_dim.txt> "IID = %e", F2D
.end
