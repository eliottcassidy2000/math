# A Salem growth rate in the mod-three Gilbreath height cycle

The [gap-16 eight-cycle](https://github.com/eliottcassidy2000/math/commit/2fd70faf18df3091f245bcad6e4fb3439d6162d5) and the [pair-of-pants transition for a raised height graph](https://github.com/eliottcassidy2000/math/commit/367523cd9d07a220d2643b249b357ba349dbabd3) concern the possible height walks. Here retain the actual mod-three restriction. For the full family H=3k+1, k≥1 (raw gap cap 2(H+1)), the contracted height graph is an alternating one/two-edge clock with one defect. Its limiting exponential growth is the degree-four Salem number **1.7220838057…**, strictly larger than the bulk Fibonacci rate. This is mod-three-admissible tape growth, not the count of actual prime gaps or an asymptotic for their occurrence.

## Exact lift for H−1 at any depth

Each normalized gap g uses raw increment 2(g+1). A tape is mod-three-admissible if its partial sums can start at a nonzero residue and remain nonzero. Equivalently its nonzero raw residues alternate after deleting zero increments. Height H is gone after two cuts: attaining it at depth two requires three top entries in {0,H}; their raw residues are opposite and nonzero, so they alternate and the second difference vanishes.

For an H−1 apex at depth at least two, its entire row-two ancestor word takes values 0,H−1, since it reaches the cap at that row. A first-row value H−1 is impossible: both candidate parent pairs (0,H−1) and (1,H) use equal nonzero raw residues. Therefore a row-two H−1 comes from first-row (1,H). Propagate through the row-two zeros (equal parents) and other H−1 cells to see that the entire first row is in {1,H}. In other words the top gaps make a unit-step walk around C_(H+1), with the long move between 0 and H. Conversely for such a top walk mark every long move with W=1, others W=0. The first row is 1+(H−1)W; all later rows are (H−1) times the corresponding binary Pascal differences of W. Thus the apex is H−1 exactly when the Lucas read of degree d−1 on those long-edge marks equals one.

In such a cyclic walk a vertex labeled g≡2 mod 3 is a zero raw increment. Its two neighbors contribute opposite nonzero residues, so the walk must go straight through it, not immediately turn back. There are no neighboring zero vertices. Along every other edge and across the wrap the nonzero residues already alternate. This proves an exact two-way mod-three characterization, including half-edges at either boundary. Suppress the k forced vertices: the remaining even cycle has 2k+2 vertices. Edge lengths alternate 1 and 2, except for the marked seam where a single length-2 edge is changed to length 1. Equivalently there are three consecutive unit edges around that seam.

## Perron root and its Salem limit

At a trial length variable z in (0,1), put weight z on a unit edge and z² on a double edge in the symmetric transfer matrix M_k(z). Its equation ρ(M_k(z_k))=1 gives the exponential path rate λ_k=1/z_k, since double edges can be expanded into two directed one-step chains, one in each direction, that enforce traversal. Equivalently sum the weighted walk generating function and take its positive singularity. The expanded directed graph is strongly connected; allowing all starts gives the same growth exponent for every endpoint. Starting or ending inside a half-edge changes only bounded factors for fixed k. Both Lucas outcomes have that same exponent: take any prefix ending at normalized vertex 0 and append either 0→1 or 0→H. Both continuations are legal, and only the last Newton coefficient changes, which has value one. Thus a positive fraction (depending on k) of the mod-three candidate walks really carry the high apex, rather than the graph count being a parity-free upper bound.

To compute the k→∞ limit, consider the infinite alternating line with the same one-edge defect. The bulk matrix without the defect has row sum z+z², hence reciprocal growth φ. At the defect let the two incident vertex weights be 1 and reflect the sequence. Set a=z, b=a² and r=1−a. Outward from each incident vertex put the pairs
```
(t, a t), (r t, r a t), (r² t, r² a t), …,   t=(1−a)/a.
```
This positive sequence solves M w=w exactly when a²=(1−a)(1−a³), as can be seen at the defect vertex (1=a+a t), the first outside vertex (t=a+a³ t), and then every repeated pair (a t=b t+a r t). Equivalently
```
a⁴−a³−a²−a+1=0.
```
Its unique root in (0,1) is a=1/Λ with Λ+Λ^(−1)=(1+√13)/2. The reciprocal quartic is irreducible: the discriminant of the quadratic for Λ over Q(√13) is y−1, where y=(1+√13)/2; its field norm is −3, so it cannot be a square. The other reciprocal pair comes from y=(1−√13)/2 in (−2,2), and lies on the unit circle. Thus Λ is a Salem number.

Periodize the decaying vector w in translates of the 2k+2-vertex ring. Away from the two incident seam vertices it remains an exact positive eigenvector equation. At those vertices there is a positive residual of size O(r^k) from the distant translates, while the vector there has value at least one. The positive-vector Perron bounds give 1<ρ(M_k(a))≤1+O(r^k). For z≤a, entrywise M_k(z)≤(z/a)M_k(a), so z_k lies between a/ρ(M_k(a)) and a. Hence
```
0 < λ_k − Λ = O((1−1/Λ)^k).
```

Two small exact values connect this seam to different older clocks. At k=1, the weighted four-cycle has bipartite off-diagonal block [[a,a²],[a,a]]. The determinant condition, in λ=1/a, is λ⁶−3λ⁴−2λ+1=(λ³−λ²−2λ+1)(λ³+λ²+1), so λ₁=2 cos(π/7). This is a real cyclotomic direction, not a Platonic face count. At k=2, reflect the six-cycle through the defect and the opposite unit edge. The three-variable quotient has diagonal (a,0,a) and off-diagonal (a,a²), giving 1−a−a²−a⁴=0. Consequently λ₂ is the square of the plastic constant, using y(y−1)²=1 for y=λ₂. The first sizes and the limit are therefore distinct from the homogeneous Fibonacci rate, even though the bulk alternates the same length-one/length-two paths.

The archive parallel is the [marked Singer mixed cycle](https://github.com/eliottcassidy2000/math/blob/0f1d2b474d2da58325d8df364c3b9248e2a1dddb/05-knowledge/results/fermat_singer_joint_two_three_cycle_monodromy_20261211.md): keep the wrap and the comparison before projecting. That result does not imply this Salem law. Nor is the mod-three carrier the full primorial wheel. Extra moduli, and actual prime gaps with no uniform raw cap, remain separate proof obligations.


### The convergence exponent is sharp

For the periodized vector V, the only two residual coordinates have the same exact value
```
E = (a−a²)(1+a)t r^k / (1−r^(k+1)).
```
The nearest translated exterior pairs lie at indices 1±(2k+2); their summed contribution is (1+a)t r^k, and the others form the geometric series. Therefore the Rayleigh quotient gives ρ(M_k(a))−1 ≥2E/||V||². The norm is bounded uniformly by the ℓ¹ norm of the infinite vector (periodization preserves its sum). Together with the positive-vector upper bound this gives ρ(M_k(a))−1 ≍ r^k. Finally (z/a)² M_k(a) ≤ M_k(z) ≤ (z/a) M_k(a) for z≤a, since edge lengths are one and two. Thus Λ√ρ(M_k(a)) ≤ λ_k ≤ Λρ(M_k(a)). In particular the previous error term is sharp in order:
```
λ_k − Λ ≍ (1−1/Λ)^k.
```

## Replay

Exact word classification on small caps, direct verification of the localized eigenvector equations to floating-point accuracy, and numerical rate checks (the bounds are proved above without those numerics).

```js
const A=a=>a.slice(1).map((x,i)=>Math.abs(x-a[i]));
function allowed(a){
 return [1,2].some(s=>{for(const g of a){s=(s+2*(g+1))%3;if(!s)return false;}return true;});
}
function cycle(a,H){return a.slice(1).every((x,i)=>{const d=Math.abs(x-a[i]);return d===1||d===H;});}
function capCheck(H,N){
 let count=0;
 for(let n=3;n<=N;n++){
  for(let i=0;i<(H+1)**n;i++){
   let j=i,a=Array.from({length:n},()=>{let x=j%(H+1);j=(j-x)/(H+1);return x;});
   if(!allowed(a))continue;
   let d=A(A(a));if(d.some(x=>x>=H))throw a;
   while(d.length>1)d=A(d);
   const w=a.slice(1).map((x,i)=>+(Math.abs(x-a[i])===H));
   const e=w.reduce((v,x,i)=>v^((i&(n-2))===i?x:0),0);
   if((d[0]===H-1)!==(cycle(a,H)&&e===1))throw [a,d,e];
   if(cycle(a,H)){
    const alt=a.every((x,i)=>i===0||i===a.length-1||x%3!==2||a[i-1]!==a[i+1]);
    if(!alt)throw a;
   }
   count++;
  }
 }
 return count;
}
const root=(1+Math.sqrt(13))/2,z=(root-Math.sqrt(root*root-4))/2,r=1-z,t=(1-z)/z;
function edge(i){return i===0||Math.abs(i)%2===1?z:z*z;}
function v(i){i=i<=0?1-i:i;return i<=1?1:i%2===0?t*r**((i-2)/2):z*t*r**((i-3)/2);}
for(let i=-40;i<=40;i++)if(Math.abs(v(i)-edge(i-1)*v(i-1)-edge(i)*v(i+1))>1e-12)throw i;
function rho(k,x){
 const n=2*k+2, edges=Array.from({length:n},(_,i)=>i===0||i%2?x:x*x);
 let a=Array(n).fill(1),last=0;
 for(let j=0;j<1000;j++){
   const b=a.map((v,i)=>v+edges[(i+n-1)%n]*a[(i+n-1)%n]+edges[i]*a[(i+1)%n]);
   last=Math.max(...b);a=b.map(v=>v/last);
 }
 return last-1;
}
function gr(k){let a=.48,b=z;for(let i=0;i<52;i++){const c=(a+b)/2;if(rho(k,c)>1)b=c;else a=c;}return 1/((a+b)/2);}
console.log([capCheck(4,7),capCheck(7,5),capCheck(10,4)],[1,2,4,8,16].map(gr));
```
