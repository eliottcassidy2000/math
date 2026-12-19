# One algebraic specialization keeps every Petersen bond a unit

The [degree-four integral polynomial lift](https://github.com/eliottcassidy2000/math/blob/48af12bd8af003eb052e4a142e7bd089d2bed2a4/research/petersen-universal-binary-polynomial-charge-primitive-bonds.md) ensures that each bond is nonzero over every F_p(t). Primitive coefficients alone do not guarantee a common fixed specialization. Here is a different degree-four column for which a *single positive real algebraic integer* makes every bond a unit, so it passes at **every prime ideal of one number field**. The field degree is at most 215, not claimed minimal.

Keep the usual outer vertices 0,…,4, inner vertices 5,…,9, and root 9. Use the positive nonroot charges
```
t², 1, t³, 1, t, 1, t, t, t⁴
```
and put the negative sum at the root. Every connected, co-connected shore away from the root has its largest exponent exactly once. For example, this is a ranked deletion certificate: remove vertices 8,2,0 as singleton layers, then {4,6,7}, then {1,3,5}; among the shores still present at each step no shore contains two vertices of the removed layer. The replay checks the statement on all 191 unoriented bonds. Their sums are 65 distinct monic polynomials g, of total degree 214.

Let F(t)=t·∏g(t)−1, taking one factor for each distinct polynomial. It is monic of degree 215. Since F(0)=−1 and F(1)>0, choose a real root α in (0,1), and set K=Q(α). The equality α∏g(α)=1 proves that **each** g(α) is a unit in Z[α], with explicit inverse α times the product of the other factors. The opposite shore carries −g(α), also a unit. The same construction works before choosing a field: Z[t]/(F) is finite free over Z and the equations already invert all bond sums there. Hence every residue point above every rational prime passes. The replay additionally finds the complete mod-2 factor-degree spectrum of F: 11, 16, 188, each once. This is the spectrum of the finite-free cover, not a claim that F is irreducible over Q.

For any old spanning edge support, quotient by its oriented incidence columns, leaving one coordinate per component. If the support is disconnected, contract its components and take a leaf of a spanning tree of the resulting connected graph. That whole component and its complement are connected in the original graph. Its quotient coordinate is therefore a unit. The specialized new column splits off a free direct summand, and the remaining quotient is free, not merely torsion-free. If the support is connected the total-zero mark maps to zero. These assertions are invariant under base change from the specialization ring.

The elementary mechanism is not specific to Petersen: for any finite connected rooted graph, giving different exponents to all nonroot vertices makes every nonroot shore sum monic; then the same product-minus-one equation inverts them all. The ranked chart above compresses that coloring for Petersen. The degree-four polynomial column is sharp among universal polynomial columns by the [binary charge obstruction](https://github.com/eliottcassidy2000/math/blob/f86a015ae15b6d5651b07163310541106a5b1fa0/research/petersen-small-characteristic-charge-exact-five-and-three.md). This makes the comparison after a finite base change; it does **not** descend the scalar to Z, give arithmetic Frobenius on one object, or construct an absolute shtuka.

## Replay

```js
const E=Array(10).fill(0);
function edge(i,j){E[i]|=1<<j;E[j]|=1<<i;}
for(let i=0;i<5;i++){edge(i,(i+1)%5);edge(i+5,5+(i+2)%5);edge(i,i+5);}
function conn(m){let a=m&-m,t=a;while(t){let b=t&-t;t^=b;let n=E[31-Math.clz32(b)]&m&~a;a|=n;t|=n;}return a===m;}
const B=Array.from({length:511},(_,i)=>i+1).filter(m=>conn(m)&&conn(1023^m));
const e=[2,0,3,0,1,0,1,1,4],G=new Map();
for(const m of B){
 const g=Array(5).fill(0);e.forEach((j,i)=>g[j]+=m>>i&1);
 while(g.at(-1)===0)g.pop();
 if(g.at(-1)!==1)throw Error("not monic");
 G.set(g.join(),g);
}
const shapes=[...G.values()];
if(B.length!==191||G.size!==65||shapes.reduce((s,g)=>s+g.length-1,0)!==214)throw Error("degree");
const mul=(a,b)=>{let c=0n;for(;b;b>>=1n,a<<=1n)if(b&1n)c^=a;return c;};
const deg=a=>a?a.toString(2).length-1:-1;
function div(a,b){let q=0n;while(deg(a)>=deg(b)){
 const h=BigInt(deg(a)-deg(b));q^=1n<<h;a^=b<<h;
}return[q,a];}
function gcd(a,b){while(b)[a,b]=[b,div(a,b)[1]];return a;}
const f=(shapes.reduce((w,g)=>mul(w,g.reduce((s,a,i)=>s|BigInt(a%2)<<BigInt(i),0n)),1n)<<1n)^1n;
let der=0n;
for(let i=1;i<=deg(f);i+=2)if(f>>BigInt(i)&1n)der|=1n<<BigInt(i-1);
if(gcd(f,der)!==1n)throw Error("squarefree");
let h=2n,rem=f,z=[];
for(let i=1;i<=deg(f)&&rem!==1n;i++){
 h=div(mul(h,h),f)[1];
 const g=gcd(rem,h^2n);
 if(g!==1n){rem=div(rem,g)[0];z.push([i,deg(g)/i]);}
}
if(rem!==1n||JSON.stringify(z)!=="[[11,1],[16,1],[188,1]]")throw Error("mod-2 degrees");
```
