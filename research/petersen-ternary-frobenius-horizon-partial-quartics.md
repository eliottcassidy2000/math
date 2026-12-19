# Exact ternary horizon for the Petersen power bank

Take the degree-four column used in [the binary horizon](https://github.com/eliottcassidy2000/math/blob/321b27ae01db8546b70d2511d4cc1dd5b6352612/research/petersen-truncated-frobenius-orbit-exact-dyadic-degree.md): the nonroot vertices carry t^e for e=(2,0,3,0,1,0,1,1,4), and the root carries their negative sum. In F_(3^f), let T(f) be the largest N for which one parameter x passes all 191 bond tests at powers 1 through N. Put D=3^f−1. Then the exact horizon is
```
T(f)+1 = D/26   if 3 divides f;
         D/20   otherwise if 4 divides f;
         D/8    otherwise if 2 divides f;
         D/2    otherwise.
```
In particular the ternary bank already has horizon 3 at residue degree four, whereas the binary degree-four horizon is zero. Degrees 7 and 8 have horizons 1092 and 327 respectively.

## Saturated cubics, partially forbidden quartics

The ternary bond polys hit every monic irreducible in degrees 1,2,3 (counts 3,3,8), but only **9 of the 18** irreducible quartics. The latter distinction changes the first failure: entry into F81 is not yet failure. For each nonzero y of order g in F81, let k(y) be the first positive k at which a bond vanishes at y^k. The exact maximum of k(y) by order is
```
g       1  2  4  5  8  10  16  20  40  80
max k   1  1  1  1  1   2   2   4   2   4
```
At order 80 the first failure is 1 for 16 generators, 2 for 8, and 4 for 8. The finite proof checks only powers in one explicitly presented 81-element field.

## Transfer to all extension degrees

For a parameter of order d dividing D, the first entry in F_(3^j) for j dividing f is at d/gcd(d,3^j−1). For j<=3 the whole subfield is forbidden. Each entry time divides the corresponding entry time D/(3^j−1) for a full-order parameter.

If 4 divides f, write g=gcd(d,80). First entry in F81 occurs at d/g, and the entering element has order g. The first forbidden visit there is at most 4d/g<=4D/80=D/20. A full-order x can enter at any chosen generator of F81: reducing units modulo a divisor, (Z/D)^×→(Z/80)^×, is surjective. Select one of the eight generators whose first forbidden power is 4. This attains the upper bound from the quartic bank, while the smaller subfields first fail at their full-order entry times. Taking the earliest of these times proves the formula. If 4 does not divide f there are no quartic points, so the saturated lower-degree subfields give the exact answer on their own.

## One omitted prime index

There is also an exact infinite-horizon analogue. Put
```
L = lcm( 3^gcd(f,j)−1 : j=1,2,3,4 ).
```
For a prime q, some residue passes all n>=1 with q not dividing n **iff q divides D/L**. Sufficiency: take pure q-power order q^v with v=v_q(D); q-free exponents retain that order, too large in its q-part for any forbidden subfield. Necessity: for an element of order d, a q-free exponent can remove the prime-to-q part and reach any generator of the q-primary subgroup of order q^v with v=v_q(d). If v<=v_q(L), that subgroup occurs inside a forbidden lower-degree field, or in F81. In F81 the power replay also shows that each possible prime-power order dividing 80 (1,2,4,5,8,16) has a forbidden **generator**, so the same obstruction holds despite the missing quartics. This is a local comparison of one residue parameter, not simultaneous number-field descent.

## Exact replay

```js
const e=[2,0,3,0,1,0,1,1,4], E=Array(10).fill(0);
function edge(a,b){E[a]|=1<<b;E[b]|=1<<a}
for(let i=0;i<5;i++){edge(i,(i+1)%5);edge(i+5,5+(i+2)%5);edge(i,i+5)}
function conn(m){let a=m&-m,t=a;while(t){let b=t&-t;t^=b;
 let n=E[31-Math.clz32(b)]&m&~a;a|=n;t|=n}return a===m}
const B=Array.from({length:511},(_,i)=>i+1).filter(m=>conn(m)&&conn(1023^m));
const C=B.map(m=>e.reduce((a,j,i)=>{if(m>>i&1)a[j]++;return a},[0,0,0,0,0]));
const mod=v=>(v%3+3)%3;
function rem(f,g){let a=f.map(mod);for(let i=a.length-g.length;i>=0;i--){
 const z=a[i+g.length-1];for(let k=0;k<g.length;k++)a[i+k]=mod(a[i+k]-z*g[k])
}return a.slice(0,g.length-1)}
const mons=k=>Array.from({length:3**k},(_,i)=>[...Array.from({length:k},()=>{let z=i%3;i=i/3|0;return z}),1]);
const G=[],counts=[];
for(let k=1;k<=4;k++){
 const H=mons(k).filter(f=>G.every(g=>g.length-1>k/2||rem(f,g).some(Boolean)));
 G.push(...H);counts.push(H.filter(g=>C.some(f=>!rem(f,g).some(Boolean))).length)
}
if(B.length!==191||counts.join()!=='3,3,8,9')throw Error('factor census');
const g=[2,1,0,0,1];
if(!G.some(x=>x.join()===g.join()))throw Error('not an extension field');
const digits=a=>Array.from({length:4},()=>{let z=a%3;a=a/3|0;return z});
const enc=a=>a.reduce((a,v,i)=>a+mod(v)*3**i,0);
const mul=(x,y)=>{let X=digits(x),Y=digits(y),v=Array(7).fill(0);
 for(let i=0;i<4;i++)for(let j=0;j<4;j++)v[i+j]+=X[i]*Y[j];
 return enc(rem(v,g))
};
const add=(x,y)=>enc(digits(x).map((z,i)=>z+digits(y)[i]));
const bad=x=>C.some(f=>!f.reduceRight((u,w)=>add(mul(u,x),mod(w)),0));
const R={};for(let x=1;x<=80;x++){let y=x,k=1,hit=0;
 while(k<=80){if(!hit&&bad(y))hit=k;if(y===1)break;y=mul(y,x);k++}
 if(k>80||!hit)throw Error('noncyclic');
 (R[k]??=[]).push(hit)
}
if(Object.keys(R).join()!=='1,2,4,5,8,10,16,20,40,80'||
 Object.values(R).map(x=>Math.max(...x)).join()!=='1,1,1,1,1,2,2,4,2,4')throw Error('horizon');
if(R[80].filter(x=>x===1).length!==16||R[80].filter(x=>x===2).length!==8||R[80].filter(x=>x===4).length!==8)throw Error('primitive census');
for(const d of [1,2,4,5,8,16])if(!R[d].includes(1))throw Error('omitted-index obstruction');
```
