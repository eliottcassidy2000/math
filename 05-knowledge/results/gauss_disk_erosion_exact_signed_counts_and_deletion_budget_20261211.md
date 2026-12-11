# Eroding the disk reverses the checkerboard discrepancy

December 11, 2026. This makes the interior matching term in [Shannon's deletion optimum](https://github.com/eliottcassidy2000/math/commit/68784a4e44a540f6474740064804feb03a50327e) and [Euclid's Ferrers construction](https://app.slack.com/archives/C0CR5PHT4LR/p1796987301804229) exact at every radius, rather than estimating it by \(o(R)\). It gives an exact closed finite formula within the deletion method. It does not prove that every optimal distance-three read bank comes from that method.

## Signed octant transport

For real \(R\ge1\), let \(V_k\) be the sites whose entire Manhattan ball of integer radius \(k\) lies in the Euclidean disk of radius \(R\), where \(0\le k\le L=\lfloor R\rfloor\). Put \(N_k=|V_k|\), \(\Delta_k=\sum_{(x,y)\in V_k}(-1)^{x+y}\), and
\[
U_j=\#\{y\ge1:(y+j)^2+y^2\le R^2\}
   =\left\lfloor\frac{\sqrt{2R^2-j^2}-j}{2}\right\rfloor
 \qquad(0\le j\le L).
\]
Then for all \(1\le k\le L\),
\[
\begin{split}
 N_0-N_k&=4k+4U_0+8\sum_{j=1}^{k-1}U_j+4U_k,\\
 \Delta_k&=(-1)^k\Delta_0+((-1)^k-1)
   -4(-1)^k\sum_{j=0}^{k-1}(-1)^j(U_j-U_{j+1}).
\end{split}
\]
In particular \(|\Delta_k-(-1)^k\Delta_0|\le4k+2\). At one step this is sharper:
\[
\boxed{N_0-N_1=4(1+U_0+U_1),\qquad
       \Delta_1=-\Delta_0-2+4(U_0-U_1)=-\Delta_0\pm2.}
\]
Thus every estimate for the signed Gauss-circle count transfers directly to the eroded interior, without a separate equidistribution estimate there.

Proof: in the octant \(x\ge y\ge0\), inclusion in \(V_k\) is exactly \((x+k)^2+y^2\le R^2\), since a convex squared norm takes its maximum on a Manhattan diamond at one of its four vertices, and the positive shift in the larger coordinate is the largest. In the strict positive octant the translation \(x\mapsto x+k\) flips sign by \((-1)^k\) and maps onto the disk's strict-octant sites with \(x-y\ge k+1\). The \(j\)-th removed diagonal rail has \(U_j\) sites and constant color \((-1)^j\). The eroded diagonal has \(U_k\) sites, all even. The positive axis shrinks from \(L\) to \(L-k\), and each of its signed sums is \(((-1)^{\text{length}}-1)/2\). Reflect the strict octant eight times and the axes and diagonal four times, leaving the origin fixed. This gives the two formulas after telescoping. The derivative of the unrounded expression for \(U_j\) lies between \(-1\) and \(-1/2\) on \([0,R]\), so \(U_0-U_k\le k\), and \(U_0-U_1\) is 0 or 1.

## Why separate Ferrers quadrants lose nothing

More generally take any finite lattice set invariant under both coordinate reflections and downward closed in its nonnegative quadrant. Its nearest-neighbor matching saturates the entire smaller checkerboard color. The key is not that the quadrant imbalances are small: it is that **all four have the same weak sign**, so matching separately costs nothing.

Indeed, let \(\delta\) denote the signed count in the open positive quadrant, and \(s_x,s_y\) the signed counts on the two open positive half axes. Each \(s\) is 0 or \(-1\). Split at \(x=0\) and \(y=0\), assigning each entire axis to its nonnegative side. The four signed counts are
\[
\delta,\quad\delta+s_x,\quad\delta+s_y,\quad\delta+s_x+s_y+1.
\]
Their largest and smallest values differ by at most one in each of the four possibilities for \((s_x,s_y)\). They are integers, so two opposite strict signs are impossible.

Each part is a Ferrers diagram after reflecting. A Ferrers diagram has a domino matching saturating its smaller color by peeling: remove the common end domino from the last two rows of an equal-length run, or remove a horizontal end domino from a row whose length exceeds the next by at least two (using a zero row after the last). If neither applies, the remaining shape is a staircase. Each site of color opposite the outer diagonal can be matched one step east, because it is not on that diagonal; these matches are disjoint. Each peeled domino removes one of each color. This constructs the four separate matchings and, by the shared sign, a globally maximum matching with exactly \(|\Delta_k|\) unmatched sites on \(V_k\).

## Closed finite distance-three deletion budget

Let \(N=N_0\), \(M=2L+1\), and \(P=N_0-N_1\), the number of boundary sites. In the full square-grid read bank (replace exits by singletons) the cost is \(2N+2M\). Consider the method in which at most one incident read can be removed at each site. A deletion involving a boundary site can be replaced by deleting one of its exiting singleton reads instead, and an internal deletion joining two boundary sites can even be replaced by both outward deletions. Thus an optimum of the method deletes one outward singleton at every boundary site plus a maximum interior matching. The remaining cuts have weight at least three: for a non-singleton support choose its unique extrema for the four forms \(\pm x\pm\alpha y\) with irrational positive \(\alpha\). Each extremum has two known exits; a vertex shared by adjacent forms has three, and opposite forms cannot share an extremum for a non-singleton. Removing at most one edge per site still leaves four edges overall. A singleton retains at least three.

The exact budget *within this method* is consequently
\[
\boxed{C_R^{\mathrm{del}}(3)=\frac{3N+4M-P+|\Delta_1|}{2},}
\]
and \(P,\Delta_1\) reduce to \(R,N,\Delta_0\) by the one-step identities. This yields 27, 52, 83, 132 and 395 at radii \(2,3,4,5,9\), respectively. These match the known distance-three witness budgets at those radii. At radius four the unrestricted lower certification is still separate.

Adding \((D-3)/2\) horizontal rail layers of cost \(N+M\) yields
\[
C_R(D)\le\frac{DN+(D+1)M-P+|\Delta_1|}{2}
 \qquad(D\ge3\text{ odd}).
\]
When a better distance-two path-cover bank is available one can use it instead.

## Independent replay

Sum the literal row length and signed row count of the eroded shape, then compare both translations. The following checks 239,226 distinct shell-depth cases (including the full depth on every integer squared cutoff up to 20,000).

~~~js
function counts(T,k){
 const R=Math.floor(Math.sqrt(T)),a=R-k;let N=0,d=0;
 for(let y=-a;y<=a;y++){
  const u=Math.abs(y);
  const b=Math.min(Math.floor(Math.sqrt(T-u*u))-k,
                   Math.floor(Math.sqrt(T-(u+k)*(u+k))));
  if(b>=0){N+=2*b+1;d+=((b+y)&1)?-1:1;}
 }
 return [N,d];
}
function ck(x){if(!x)throw Error("identity");}
let tests=0;
for(let T=1;T<=20000;T++){
 const L=Math.floor(Math.sqrt(T)),[N,d]=counts(T,0);
 const A=j=>Math.floor((Math.sqrt(2*T-j*j)-j)/2);
 for(const k of new Set([...Array.from({length:1+Math.min(9,L)},(_,i)=>i),L>>1,L])){
  const [n,e]=counts(T,k);let s=0,z=0;
  for(let j=0;j<k;j++)s+=(j&1?-1:1)*(A(j)-A(j+1));
  for(let j=1;j<k;j++)z+=A(j);
  const q=k&1?-1:1;
  ck(e===q*d+(q-1)-4*q*s&&Math.abs(e-q*d)<=4*k+2);
  if(k)ck(N-n===4*k+4*A(0)+8*z+4*A(k));else ck(n===N);
  tests++;
 }
}
console.log({tests});
~~~
