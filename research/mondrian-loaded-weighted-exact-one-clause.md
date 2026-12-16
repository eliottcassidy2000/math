# A loaded affine adder and exact-one integer gate in a weighted seam network

[The three-terminal exact-one gate](https://github.com/eliottcassidy2000/math/blob/c79f6a055a47dadee6a3d44a7aa8433673e0417b/research/mondrian-star-affine-exact-one-rational-gate.md) needs a terminal height encoding the sum of three Boolean marks. Here is an explicit weighted seam network that builds that sum and remains a correct integer gate **after** attaching the clause, not merely when the terminals of the two subnetworks are independently held fixed.

The result is for **positive rational edge areas**, externally supplied binary input ports, and integer seam-coordinate feasibility. It does not yet construct equal-area noncongruent tiles, input fanout, a global square, or a reduction from SAT.

## One-node affine adder

An edge of area weight \(w\) between a terminal at \(q\) and the hidden node at \(u\) contributes \(w/(u-q)\) to the signed balance at \(u\); the sign selects the orientation according to the order of heights. For each bit \(b\), give the adder the pair of ports
\[
       (20b,\;56+20b)
\]
with weight 111 on each. Also include fixed ports 26 and 50 of weight 132, and ports 20 and 56 of weight 25. For \(s\) equal to the ordinary sum of the bits, the unique zero is
\[
                  u_s=35+2s .
\]
Indeed the balance is strictly decreasing between the lower and upper ports, and the four substitutions are exact rational identities. The code below checks those identities. This uses a 20-unit rail to generate a two-unit sum step; there is no amplification of the boundary perturbations.

## Attach and balance the load

Scale all the adder weights by \(2A\), where \(A>0\). Attach a gate node \(x\) with three area-\(A\) edges to \(27,u,43\), with \(27<x<u<43\). Also attach an area-\(2A\) compensating edge from \(u\) to the fixed port 49. Write \(B(u)\) for the adder balance including the scale \(2A\). The balance at \(u\) of the coupled system is
\[
           B(u)+\frac{A}{u-x(u)}-\frac{2A}{49-u}=0 ,
\]
where \(x(u)\) is the unique star solution with boundary \(27,u,43\).

For \(|u-u_s|\le1/2\) we have \(34.5\le u\le41.5\). Star balance gives \(1/(x-27)>1/(u-x)\), hence \(u-x>(u-27)/2\ge 15/4\). Also \(49-u\ge15/2\). Both positive terms in the difference are therefore at most \(4A/15\), so the absolute load is at most \(4A/15\). Each of the six input edges has absolute drop at most 42 on that interval. Thus
\[
   -B'(u)\ \ge\ 6(222A)/42^2 \ =\ 37A/49 .
\]
At each endpoint of the half-unit interval the unloaded balance has magnitude at least \(37A/98>4A/15\), with opposite signs. Hence a coupled solution occurs strictly within that interval. It is unique: the two-node balance is the gradient of the strictly concave log-drop objective on the convex positive-drop chamber (equivalently, eliminate \(x\) by its unique maximum). This also rules out distant competing solutions in the prescribed edge orientation.

In any **integer** coupled solution, necessarily \(u=u_s\). Under the height change \(y\mapsto(y-27)/2\) the attached gate then has terminals \(0,4+s,8\). By the four square tests in the exact-one gate, its hidden height is irrational unless \(s=1\). If \(s=1\), set \(u=37,x=31\). The load terms cancel exactly, since \(A/(37-31)=2A/(49-37)\). Thus the arithmetic test on the loaded network is exact-one. For a sufficiently divisible common weight multiplier \(A\), all edge widths are also integers in every accepted state: choose \(A\) divisible by the lcm of the finitely many positive integral edge drops occurring there. This does not make the edge areas equal.

~~~js
const gcd=(a,b)=>b?gcd(b,a%b):(a<0n?-a:a);
const Q=(a,b)=>{let d=gcd(a,b);if(b<0n)d=-d;return[a/d,b/d];};
const add=([a,b],[c,d])=>Q(a*d+b*c,b*d);
for(let s=0;s<=3;s++){
 const x=35n+2n*BigInt(s);
 const ports=[[26n,132n],[50n,132n],[20n,25n],[56n,25n]];
 for(let i=0;i<3;i++){
  const y=i<s?20n:0n;ports.push([y,111n],[y+56n,111n]);
 }
 const sum=ports.reduce((z,[q,w])=>add(z,Q(w,x-q)),[0n,1n]);
 if(sum[0]!==0n)throw Error('affine adder balance');
}
~~~

The proper next transfer test is to replace the unequal weighted edges by rational equal-area modules without cross-module congruence, provide input copies without fixing them externally, and control the additional reactions at those input boundaries. This calculation only solves the internal adder-to-clause loading problem.
