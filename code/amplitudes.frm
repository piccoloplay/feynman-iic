* Two-loop QED vertex: amplitudes from the Feynman rules, projection on F2(0).
*
* Conventions: metric (+,-,-,-), Feynman gauge, d dimensions, m = 1.
*   p1 = p - q/2 (incoming electron), p2 = p + q/2 (outgoing), p.q = 0; first order in q only (x^2 = 0).
*   Gamma^mu = (F1+F2) g^mu - F2 p^mu/m   (Gordon identity), between (p2slash+m) and (p1slash+m).
* Each graph is written along the electron line from p2 (left) to p1 (right). Common factor (alpha/4pi)^2,
* measure d^dk/(i pi^(d/2)) for each loop.
* Integral family: D1 = k^2, D2 = k^2-2p.k, D3 = l^2, D4 = (k+l)^2-2p.(k+l), D5 = l^2-2p.l.
#-
Off statistics;
Symbols d, x(:1), D1,...,D5, a1,...,a5;
Dimension d;
Vectors p, q, k, l, p1, p2;
Indices mu, nu, al, be, a;
Tensor T;
CFunction J;
.global

* tree and gordon normalise the projector; schwinger is the one-loop graph; massins is the one-loop graph with
* a constant inserted on one electron line (mass counterterm); corner = IIc, selfenergy = IId, ladder = IIa, crossed = I
#define GRAPHS "tree,gordon,schwinger,massins,corner,selfenergy,ladder,crossed"

#define A2 "(g_(1,p2)-g_(1,k)+gi_(1))"
#define A1 "(g_(1,p1)-g_(1,k)+gi_(1))"
#define B1 "(g_(1,p1)-g_(1,k)-g_(1,l)+gi_(1))"
#define B2 "(g_(1,p2)-g_(1,k)-g_(1,l)+gi_(1))"
#define C1 "(g_(1,p1)-g_(1,l)+gi_(1))"
#define C2 "(g_(1,p2)-g_(1,l)+gi_(1))"

#do G = {`GRAPHS'}
#if `G' == tree
  #define NUM "g_(1,mu)"
  #define DEN "1"
#elseif `G' == gordon
  #define NUM "gi_(1)*p(mu)"
  #define DEN "1"
#elseif `G' == schwinger
  #define NUM "g_(1,al)*`A2'*g_(1,mu)*`A1'*g_(1,al)"
  #define DEN "D1^-1*(D2^-1+x*q.k*D2^-2)*(D2^-1-x*q.k*D2^-2)"
#elseif `G' == massins
  #define NUM "g_(1,al)*`A2'*g_(1,mu)*`A1'*`A1'*g_(1,al)"
  #define DEN "D1^-1*(D2^-1+x*q.k*D2^-2)*(D2^-2-2*x*q.k*D2^-3)"
#elseif `G' == corner
  #define NUM "g_(1,al)*`A2'*g_(1,mu)*`A1'*g_(1,be)*`B1'*g_(1,al)*`C1'*g_(1,be)"
  #define DEN "D1^-1*D3^-1*(D2^-1+x*q.k*D2^-2)*(D2^-1-x*q.k*D2^-2)*(D4^-1-x*(q.k+q.l)*D4^-2)*(D5^-1-x*q.l*D5^-2)"
#elseif `G' == selfenergy
  #define NUM "g_(1,al)*`A2'*g_(1,mu)*`A1'*g_(1,be)*`B1'*g_(1,be)*`A1'*g_(1,al)"
  #define DEN "D1^-1*D3^-1*(D2^-1+x*q.k*D2^-2)*(D2^-2-2*x*q.k*D2^-3)*(D4^-1-x*(q.k+q.l)*D4^-2)"
#elseif `G' == ladder
  #define NUM "g_(1,al)*`A2'*g_(1,be)*`B2'*g_(1,mu)*`B1'*g_(1,be)*`A1'*g_(1,al)"
  #define DEN "D1^-1*D3^-1*(D2^-1+x*q.k*D2^-2)*(D2^-1-x*q.k*D2^-2)*(D4^-1+x*(q.k+q.l)*D4^-2)*(D4^-1-x*(q.k+q.l)*D4^-2)"
#elseif `G' == crossed
  #define NUM "g_(1,be)*`C2'*g_(1,al)*`B2'*g_(1,mu)*`B1'*g_(1,be)*`A1'*g_(1,al)"
  #define DEN "D1^-1*D3^-1*(D5^-1+x*q.l*D5^-2)*(D4^-1+x*(q.k+q.l)*D4^-2)*(D4^-1-x*(q.k+q.l)*D4^-2)*(D2^-1-x*q.k*D2^-2)"
#endif

* G: part linear in q, contracted with [g_nu,g_mu] (magnetic);  V: part at q = 0, contracted with p_mu
Local G = (g_(1,nu)*g_(1,mu)-g_(1,mu)*g_(1,nu))*(g_(1,p2)+gi_(1))*`NUM'*(g_(1,p1)+gi_(1))*`DEN';
Local V = p(mu)*(g_(1,p2)+gi_(1))*`NUM'*(g_(1,p1)+gi_(1))*`DEN';
id p1 = p - x*q/2;
id p2 = p + x*q/2;
.sort
if ( expression(G) );
  if ( count(x,1) != 1 ) discard;
else;
  if ( count(x,1) != 0 ) discard;
endif;
.sort
tracen,1;
id p.p = 1;
id p.q = 0;
.sort
* derivative with respect to q, in the directions transverse to p
id x = 1;
if ( expression(G) );
  totensor q,T;
  id T(a?) = d_(a,nu) - p(a)*p(nu);
endif;
id p.p = 1;
.sort
id k.k = D1;
id l.l = D3;
id p.k = (D1-D2)/2;
id p.l = (D3-D5)/2;
id k.l = (D4-D2-D5)/2;
.sort
id D1^a1?*D2^a2?*D3^a3?*D4^a4?*D5^a5? = J(-a1,-a2,-a3,-a4,-a5);
Bracket J;
.sort
Format 255;
#write <data/`G'.txt> "G = %E;", G
#write <data/`G'.txt> "V = %E;", V
.store
#undefine NUM
#undefine DEN
#enddo
.end
