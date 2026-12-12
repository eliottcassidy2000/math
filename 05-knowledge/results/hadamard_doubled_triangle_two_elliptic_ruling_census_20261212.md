# Two elliptic counts and one marked line settle the ruling census

Use the [ruling quartic and cubic resolvent](https://app.slack.com/archives/C0CR5PHT4LR/p1797071151190429), the [elliptic count of the fourth-read zero locus](https://github.com/eliottcassidy2000/math/commit/612f35b253d6c0ab772d1484407f26e9f2ee4c87), and the [quartic critical group reader](https://github.com/eliottcassidy2000/math/commit/9e39a5a2c1afe93ef0b0607ae1135c9d343a0131). At split primes the rank-zero census can be compiled without examining every line. The first collection of counts uses two elliptic traces. On the deepest layer, distinct flagged points never share a ruling.

## The genus-four cubic clock is four copies of an elliptic point count

Over F_p with p=1 mod 12, let C be the smooth projective model of w^3=z(z^4-1)/2. It has genus four, with six totally ramified fibers for the degree-three map to z. On C put
```
A(z,w)=(-z,-w),      B(z,w)=(1/z,-w/z²).
```
They give a Klein four. The three involution quotients are isomorphic: the lift `((z+1)/(z-1),2w/(z-1)^2)` conjugates A to B, and `(iz,-iw)` conjugates B to AB. For C/A use u=z², v=w/z, y=u-v³; the equation is y²=v^6+1. Its two complementary involutions yield the elliptic models y²=x³+1 by (v²,y) and (1/v²,y/v³). The common Klein-four quotient is the first model, since B sends (v,y) to (-v,y). Denote the elliptic trace by a0.

The trace on C is the sum of the three involution-quotient traces minus twice the common-quotient trace (decompose differentials or the first étale cohomology into the four characters). Thus it is 6a0-2a0=4a0, and the count is p+1-4a0.

## Per-ruling counts

At p=1 mod 12 there are six axis fibers in each ruling. Put a1 equal to the trace of y²=3(x⁴-x²+1). Exactly (p-5-4a0)/3 ordinary fibers have a cube as their resolvent value, by the count on C. A noncube gives one rational point of the quartic gate; a cube gives zero or four. The exact count of rational projective gate directions is p-5-3a1, including six axis points; each point belongs to exactly one line in the chosen ruling. Consequently the numbers of ordinary fibers with one and four points are respectively

```
n1 = (2p-10+4a0)/3,
n4 = (p-23-9a1-4a0)/12,
n0 = p-5-n1-n4.
```

At p=11 mod 12 there are no axis fibers. The equianharmonic quartic has nonsquare discriminant class -3, so Frobenius has odd permutation, and the only rational counts are two (transposition) and zero (four-cycle). The exact gate count in that residue class is p+1+3a1, yielding n2=(p+1+3a1)/2 and n0=p+1-n2. Thus the only remaining refinement of the tree valuations is the eighth read.

## No two eighth-read directions occupy one ruling line

Normalize s=1 and multiply the u coordinates by 3. Their squares are the three roots of g(Y)=Y³+12Y²-1152. A successful split has exactly 48 points obtained by permutations and signs of (a,b,c), with a²,b²,c² the roots of g. Two such points can share a ruling only if their quadric pairing vanishes, i.e. a a' + b b' + c c' +12=0 in the scaled coordinates. The following exact integer identity excludes collisions:
```
product over the 47 nonidentity signed permutations
    (12 + a a' + b b' + c c')  =  -2^114 * 3^42 * 5² * 7 * 13.
```
The product is computed in the monic splitting algebra below, so the identity specializes directly. The primes 5,7,13 do not admit the eighth read (the requisite three squared roots fail; for 5 the quinary read is already bounded by four). Hence every successful prime puts the 48 points on 48 distinct lines in each ruling, adding exactly two to the valuation of each marked line. Signed coordinate permutations act simply transitively on the 48 points. Their determinant-one subgroup preserves each ruling and has two point orbits of 24; the other coset swaps the rulings. Thus to count marked lines in either ruling, test **both** lines through a single point. Each test accounts for 24 lines in each ruling; if the tests agree all 48 fall in one bucket, and otherwise the two buckets get 24 each. At 15073 the two tests differ, as in [Euler's Kummer comparison](https://app.slack.com/archives/C0CR5PHT4LR/p1797071344815789).

For example at p=3049 the gate roots for u in s=1 are 401,443,825 up to signs and permutations. The two isotropic directions at s=0 on its two rulings are (1,660,1748) and (1,819,2727). The quartic reader gives one rational point on each. The traces a0=86 and a1=-22 give 2144 one-point, 240 four-point, 660 zero-point and six axis lines per ruling; exactly 48 of the 2144 one-point lines receive the last extra two digits.

## Replays

Direct point and fiber counts at small split primes:

```js
const chis=(p)=>{const s=new Set(Array.from({length:p-1},(_,i)=>(i+1)**2%p));return x=>{x=(x%p+p)%p;return x===0?0:s.has(x)?1:-1;};};
for(const p of [13,37,61,73,97,109,157,181,193,229,241,277,313,337,349,373,397,409,421]){
const mod=x=>(x%p+p)%p,chi=chis(p);
const a0=-Array.from({length:p},(_,x)=>chi(x*x*x+1)).reduce((a,b)=>a+b,0);
const a1=-chi(3)-Array.from({length:p},(_,x)=>chi(3*(x**4-x*x+1))).reduce((a,b)=>a+b,0);
let H=1,h=[0,0,0,0,0],axes=0;
const cs=Array(p).fill(0);for(let w=0;w<p;w++)cs[mod(w*w*w)]++;
for(let z=0;z<p;z++){
 const z2=mod(z*z),z3=mod(z*z2),z4=mod(z*z3);
 const f=mod(z*(z4-1)*(p+1)/2);H+=cs[f];
 if(!f){axes++;continue;}
 let n=0;for(let t=0;t<p;t++){const t2=mod(t*t),t3=mod(t*t2),t4=mod(t*t3);
 if(!mod(t4+4*z3*t3+6*z2*t2+4*z*t+z4))n++;}
 h[n]++;
}
const N1=(2*p-10+4*a0)/3,N4=(p-23-9*a1-4*a0)/12;
if(H!==p+1-4*a0||axes!==5||h[1]!==N1||h[4]!==N4||h[2]||h[3])throw Error(JSON.stringify({p,H,a0,a1,h,N1,N4}));
}
```

Exact product calculation (basis A^i B^j a^s b^t c^r with exponents bounded by 3,2,2,2,2):

```js
const rel=(z,k,s)=>{
 while(k.some((e,i)=>e>=[3,2,2,2,2][i])){
  const i=k.findIndex((e,i)=>e>=[3,2,2,2,2][i]),v=k.slice();v[i]-=[3,2,2,2,2][i];
  const put=(r,m)=>{const w=v.map((e,i)=>e+r[i]);rel(z,w,s*BigInt(m));};
  if(i===0){put([0,0,0,0,0],1152);put([2,0,0,0,0],-12);}
  if(i===1){put([0,1,0,0,0],-12);put([1,1,0,0,0],-1);put([2,0,0,0,0],-1);put([1,0,0,0,0],-12);}
  if(i===2)put([1,0,0,0,0],1);
  if(i===3)put([0,1,0,0,0],1);
  if(i===4){put([0,0,0,0,0],-12);put([1,0,0,0,0],-1);put([0,1,0,0,0],-1);}
  return;
 }
 const id=k.join("");z.set(id,(z.get(id)||0n)+s);
};
let prod=new Map([["00000",1n]]);
for(let i=0;i<3;i++)for(let j=0;j<3;j++)if(i!==j)for(let k=0;k<8;k++){
 let perm=[i,j,3-i-j];if(i===0&&j===1&&k===0)continue;
 const F=new Map([["00000",12n]]);
 for(let s=0;s<3;s++){const a=[0,0,0,0,0];a[s+2]++;a[perm[s]+2]++;rel(F,a,k>>s&1?-1n:1n);}
 const R=new Map;
 for(const [a,C]of prod)for(const [b,D]of F)if(C&&D)rel(R,[...a].map((x,i)=>+x+(+b[i])),C*D);
 prod=R;
}
if([...prod].some(([a,c])=>a!=="00000"&&c))throw Error("not scalar");
let v=prod.get("00000"),n=v<0n?-v:v,f=[];
for(let q=2n;q<=1000000n&&q*q<=n;q++)if(n%q===0n){let e=0;do{n/=q;e++;}while(n%q===0n);f.push([String(q),e]);}
if(v!==-(2n**114n)*3n**42n*5n**2n*7n*13n)throw Error(String(v));
```
