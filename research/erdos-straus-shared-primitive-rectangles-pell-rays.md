# Shared Erdős–Straus primitive rectangles are Pell rays

**PROVED (local classification).** Fix a prime (p\equiv1\pmod4). In the [primitive rectangle graph](https://github.com/eliottcassidy2000/abstract-structures/blob/11a1138b02ef654051362c3fdcdc8d336071a021/number-theory/erdos-straus-primitive-rectangle-slope-escape.md), an edge with coprime positive sides (u,v) can carry both a Type I and a Type II mark at the same (p) only when **both marks equal (u+v)**. The full geometric list of doubly markable edges comes from one-parameter integer rays. This is a statement about sharing the primitive pair, not sharing the first denominator. For the underlying Type I and II parameter spaces see [Elsholtz–Tao, §2](https://terrytao.wordpress.com/wp-content/uploads/2011/07/egyptian-count13.pdf).

## Simultaneous-mark rigidity

Put (s=u+v). The marks (m,n\mid s) obey (mp\equiv-1) and (p\equiv-n\pmod{4uv}), so (mn\equiv1\pmod{4uv}). Both are (3\pmod4). Write
```
mn = 1 + 4juv,    j >= 1,
Q = s²/(mn) = (s/m)(s/n),
C = 4jQ - 2 >= 2.
```
Then (u^2-Cuv+v^2=Q). There is a strong descent for this particular norm: for (0<u\le v), the other root in the second coordinate is (w=Cu-v). Since (f(u)=(2-C)u^2-Q<0), where (f(z)=z^2-Cuz+u^2-Q), we have (w<u<v). If (w=-h<0), the norm equation would give (Q=u^2+Cuh+h^2\ge C+2=4jQ), impossible. Hence (0\le w<u). Replace ((u,v)) by ((w,u)), preserving the norm and gcd. Eventually one coordinate is zero; the other is the gcd, so (Q=1) for primitive sides. In fact, for any positive integer pair with these identities (Q=\gcd(u,v)^2). Now (s/m=s/n=1).

## All rays, the exact aspect gap, and witnesses

For (j\ge1), let (C=4j-2). Start at ((0,1)) and iterate ((u,v)\mapsto(v,Cv-u)). Reversing the preceding descent shows that this generates all positive primitive norm-one pairs for this (C), up to swapping sides. The sum alternates between (1) and (3\bmod4) along the ray because (C\equiv2\pmod4). Retain only pairs with sum (3\bmod4). Every such pair supports both markings for exactly the single reduced residue (p\equiv-(u+v)\pmod{4uv}): its sum squares to one modulo (4uv), so the two rules agree. Each such progression contains infinitely many primes by Dirichlet.

* At (j=1) the ray is consecutive pairs. In particular ((1,2)) covers exactly (p\equiv5\pmod8) in this lane.
* At (j=2) the ray starts ((0,1),(1,6),(6,35),(35,204),\ldots). The pair ((1,6)) works at (p=17), giving Type I denominators ((510,5,30)) and Type II ((6,17,102)).
* Any nonconsecutive shared edge has (v/u>3+2\sqrt2) when (u\le v). Indeed (v/u+(u/v)=C+1/(uv)>C\ge6). The retained (j=2) pairs approach (3+2\sqrt2), so the threshold is sharp. For fixed (j\ge2), the number through height (H) is \(\frac{\log H}{2\log((C+\sqrt{C^2-4})/2)}+O_j(1)\).

Thus the intersection of the two marked graphs is contained in these explicit sparse rays (one linear ray, the rest geometric). This does not show that every prime admits a shared rectangle, a shared first denominator, or even one representation. The intersection is strictly more selective than the [quadratic-character cut](https://github.com/eliottcassidy2000/math/blob/b90d2b12c82379b7b612c1eabcc82c15a3d53a89/research/erdos-straus-rectangle-quadratic-cut-height.md). Different edges can carry the two types and evade the rigidity.

## Structural transfer and next test

The natural lattice move is the unimodular matrix with rows ((0,1),(-1,C)). It preserves one indefinite quadratic form and gives one positive successor at fixed trace, unlike the three independent branches of the primitive Pythagorean triple tree. On the graph side, an edge in the intersection is not merely a pair of independently found local marks: multiplication and descent force them to be identical. This is a stronger registration constraint than projecting both colors onto the same character cut. One useful next question: for (p\equiv1\pmod8), what fraction of the one-color and two-color residue coverage survives if only these common Pell carriers are allowed? Density-one statements for shared first denominators do not imply a result for this smaller family.

## FINITE-EXACT replay

At height 512 the two enumerations agree: 79,852 primitive pairs, 292,238 ordered label tests and 384 shared edges (before selecting the prime).

```js
const H=512;
const gcd=(a,b)=>{while(b)[a,b]=[b,a%b];return a};
const brute=new Set(), generate=new Set();
const divs=Array.from({length:2*H+1},()=>[]);
for(let m=3;m<=2*H;m+=4)for(let s=m;s<=2*H;s+=m)divs[s].push(m);
let pairs=0, tests=0;
for(let v=1;v<=H;v++)for(let u=1;u<=v;u++)if(gcd(u,v)===1){
 ++pairs;
 for(const m of divs[u+v])for(const n of divs[u+v]){
  ++tests;
  if((m*n-1)%(4*u*v)===0){
   if(m!==u+v || n!==m)throw Error([u,v,m,n]);
   brute.add(u+','+v);
  }
 }
}
for(let c=2;c<=H;c+=4)for(let [u,v]=[0,1];v<=H;[u,v]=[v,c*v-u])if(u>0&&(u+v)%4===3)generate.add(u+','+v);
if(brute.size!==generate.size||[...brute].some(x=>!generate.has(x)))throw Error("mismatch");
console.log(pairs, tests, brute.size);

```
