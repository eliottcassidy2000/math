# Centered Gilbreath screens: join on the shared middle height

This continues the [candidate-set folds](https://github.com/eliottcassidy2000/math/blob/15eed7d11ab53063eb75de6df0a642f7be130d5a/research/gilbreath-centered-gcd-keep-holes-through-folds.md), retaining the actual shared slot in the two overlapping comparisons. It is the same distinction as [marked Ferrers fibers](https://github.com/eliottcassidy2000/absolute-shtuka/blob/3f12f5cb0576a26f2d3e7b8299341a865900bcef/notes/project11-ferrers-frobenius-fibres-20261215.md): a projection can give the right marginals but fails to specify which reports have the same label. The statements below are deterministic and do not assume independence or a prime law.

**Construction.** For three neighboring lower cells let their candidate sets be A,B,C, and let P,Q be the direct screens for their two parents, R for the apex. For each y∈B define
```
L_y = {|x−y|: x∈A} ∩ P,    M_y = {|y−z|: z∈C} ∩ Q.
J = R ∩ ⋃_(y∈B) {|u−v|:u∈L_y,v∈M_y}.
```
This contains the actual apex, since its two parent values use the same middle height. In fact it is the exact projection of all three-height solutions in the local relaxation. Pooling the L_y and M_y separately before taking their difference instead gives an upper relaxation K⊇J. In terms of the four-vertex XOR chart, this identifies the shared comparison input before combining the two local outputs; the comparison value is an integer, not just its XOR bit.

**Unconditional prime witness.** For consecutive primes (83,89,97,101,103,107), the half-gaps are (3,4,2,1,2). The depth-two centered screens are A={1}, B={1,3}, C={0}. For y=1 the two parents are (0,1); for y=3 they are (2,3). Both give apex 1. The independent marginals also pair 0 and 3 and retain a spurious 3. The new bound does not have to compute the actual value of B.

**Replay.** At depths 4–48, across the 430,380 windows of the consecutive odd-prime tape below 100,000, using only the direct centered screens on all three levels, the joined model reduces 4,995 upper bounds relative to the independent-parent sets with the same constraints; 250 previously undecided apices become provably binary. These are local certificates; the shared lower-height candidates can themselves have further correlations. This does not prove the infinite Gilbreath wall.

The direct join costs O(H³) worst-case per window on integer heights 0,…,H, excluding input-screen computation. It can skip a fiber if either side is empty. A bitset stores each local set, and differences inside a fiber can be computed with integer shifts before taking their union.

## Replay
~~~js
const lim=100000,a=new Uint8Array(lim);for(let p=2;p*p<lim;p++)if(!a[p])for(let j=p*p;j<lim;j+=p)a[j]=1;let p=[];for(let j=3;j<lim;j+=2)if(!a[j])p.push(j);let z=p.slice(1).map((v,i)=>(v-p[i])/2);
const gcd=(a,b)=>{while(b)[a,b]=[b,a%b];return Math.abs(a)}, bits=n=>{let j=n,L=[];for(;;){L.push(j);if(!j)return L;j=(j-1)&n;}}, v2=g=>{let u=0;while(!(g&1)){u++;g/=2}return u}, screen=(g,H,x)=>{if(!g)return [0,0];let b=(x>>v2(g))&1,k=Math.floor(H/g);return [g*b,g*(k-(k-b)%2)]};
function reg(z,i,t){let g=0,m=Infinity,M=-Infinity,x=0;for(let j=0;j<=t;j++){let v=z[i+j];g=gcd(g,v-z[i]);m=Math.min(m,v);M=Math.max(M,v);if((j&t)===j)x^=v}let [l,h]=screen(g,M-m,x);return [l,h,2*g||1]}

function ok(x,R){return x>=R[0]&&x<=R[1]&&(x-R[0])%R[2]===0}
let win=0,bin=0,tot=0,ex,ex2;
for(let t=4;t<=48;t++){let a=reg(z,0,t-2),b=reg(z,1,t-2),P=reg(z,0,t-1);
for(let i=0;i<z.length-t;i++){let c=reg(z,i+2,t-2),Q=reg(z,i+1,t-1),R=reg(z,i,t),L=new Set(),M=new Set(),J=new Set();
for(let y=b[0];y<=b[1];y+=b[2]){let l=[],m=[];
for(let x=a[0];x<=a[1];x+=a[2]){let d=Math.abs(x-y);if(ok(d,P)){L.add(d);l.push(d)}}
for(let z=c[0];z<=c[1];z+=c[2]){let d=Math.abs(y-z);if(ok(d,Q)){M.add(d);m.push(d)}}
for(let f of l)for(let g of m){let d=Math.abs(f-g);if(ok(d,R))J.add(d)}}
let K=new Set();for(let f of L)for(let g of M){let d=Math.abs(f-g);if(ok(d,R))K.add(d)}
if(!J.size)throw Error(i);
let high=Math.max(...K),low=Math.max(...J);if(low<high){win++;if(!ex)ex={t,i,high,low,p:p.slice(i,i+t+2),L:[...L],M:[...M],J:[...J],K:[...K]};if(low<=1&&high>1){bin++;if(!ex2)ex2={t,i,high,low,p:p.slice(i,i+t+2),J:[...J],K:[...K]}}}
tot++;a=b;b=c;P=Q}}
console.log({win,bin,tot,ex,ex2});
~~~
