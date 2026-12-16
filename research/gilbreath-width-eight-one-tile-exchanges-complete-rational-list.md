# Width eight: six rational templates give all one-tile exchanges

For every prime p>64 at which 1,...,8 have distinct eighth-power colors, consider the canonical full-arm cover formed by the eighth-power coset of the final full-block mark, with that mark omitted. Assume the mark is nonzero. Exactly six rational templates can exchange a single tile with a mark outside that coset. Each row works iff (R/B)^((p-1)/8)=1 mod p; there is no exceptional prime to test in this range.

Here c=C/D is the normalized ratio, canonical mark -B/D with B=C+5D, discarded mark d=-R/D, replacement f:

| C | D | R | B | f/d |
|---:|---:|---:|---:|---:|
| -79 | 16 | -71 | 1 | 2 |
| 35 | 1 | 71 | 40 | 1/2 |
| -87 | 32 | 71 | 73 | 2 |
| -48 | 25 | 71 | 77 | 1/2 |
| -89 | 34 | 72 | 81 | 2 |
| -49 | 26 | 72 | 81 | 1/2 |

The last two rows are switched on by the **same** eighth-power test, for 8/9, despite opposite replacement directions. The last row is [Littlewood's infinite family](https://github.com/eliottcassidy2000/math/blob/5441306102e8dbd40fd259f887c56503051e10e4/research/littlewood-gilbreath-overlapping-minima-one-tile-exchange.md). At 3617 only the fourth row fires: ratio 2747, 1878 replaced by 939. These are one-exchange covers of the canonical size; they are minima where a matching lower bound is known, including the verified all-ratio census through one million. This does not classify exchanges of two or more tiles, skipped-level tilings, or actual prime-gap tapes.

## Why the finite computation suffices for all primes

Reverse signs in the coordinates and multiply by D. The prefix is the canonical tile (and zero) together with S_j=(8+j)C+(40+floor(j/2))D, j=1,...,8. Since the coset partitions the wheel, none of a different discarded tile's cells is in the canonical prefix tile. Two distinct tiles meet at most four times for p>64: each agreement between ratios of indices is over Q because all cross-products are at most 64. Consequently four distinct matches S_j=iR are necessary. Ordered by j, there are binom(8,4) times 8*7*6*5 possibilities.

Solve the first two equations with determinant number D_0=a v-e u (where the first two rows are aC+bD=uR and eC+fD=vR). The other numerators are C_0=fu-bv, R_0=af-eb. If D_0=0 the numerator C_0 is never zero in the replay; its factors are the only potentially singular primes. Otherwise a modular solution not satisfying the two remaining equations rationally requires p dividing the gcd of their residuals, or a singular denominator. This yields 28 rational triples. For each, exclude additional primes dividing B or R, rational nonzero differences S_j-iR, and nonzero cross-products in the test of the replacement against the remaining holes. None of the resulting exceptional primes >64 is an eighth-power transversal prime (arithmetic assertions below). All 28 triples have exactly four holes over Q. The only ways to cover them leave seven rational rows; the spare row has R/B=-8. If (-8)^((p-1)/8)=1 and (p-1)/8 is even, 8 has the color of 1. If the exponent is odd, cubing 2's color gives -1, so 2's color is -1 (cubing permutes eighth roots); then 4 has the color of 1. Thus the spare row never fires. For the other rows, the surviving holes lie in the replacement tile by construction; its mark is outside the canonical coset because 2 is not an eighth power. The replacement introduces overlaps because it hits four other cells that the retained reference tiles or prefix already covered.

## Standalone arithmetic replay

```js
const A=Array.from({length:8},(_,i)=>[9+i,40+Math.floor((i+1)/2)]);
const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
function normal(c,d,b){const g=gcd(gcd(c,d),b)*Math.sign(b);return [c/g,d/g,b/g]}
function run(){
let exc=new Set(), good=new Map(), sing=0,max=0;
function factor(x){x=Math.abs(x);max=Math.max(max,x);for(let p=2;p*p<=x;p++)if(x%p===0){exc.add(p);while(x%p===0)x/=p;}if(x>1)exc.add(x);}
function test(J,I){
 const [a,b]=A[J[0]], [e,f]=A[J[1]],u=I[0],v=I[1];
 const D=a*v-e*u,C=f*u-b*v,R=a*f-e*b;
 if(!D){if(C)factor(C);else sing++;return;}
 const bad=J.slice(2).map((j,k)=>A[j][0]*C+A[j][1]*D-I[k+2]*R);
 if(bad.some(Boolean)){factor(gcd(...bad));return;}
 factor(D);if(!R)return;
 const n=normal(C,R,D);good.set(String(n),n);
}
function pick(J,I,k){
 if(J.length===4){test(J,I);return;}
 for(let j=k;j<8;j++)for(let q=1;q<=8;q++)if(!I.includes(q))pick(J.concat(j),I.concat(q),j+1);
}
pick([],[],0);
const out=[];
for(const [C,R,D] of good.values()){
 const S=A.map(([a,b])=>a*C+b*D), B=C+5*D;
 const holes=Array.from({length:8},(_,i)=>i+1).filter(i=>!S.includes(i*R));
 factor(R); if(B)factor(B);
 for(let i=1;i<=8;i++)for(let k=1;k<=8;k++)for(let j=1;j<=8;j++)
 if(holes.length)factor((holes[0]*k-j*i)*R);
 for(let i=1;i<=8;i++)for(const s of S)if(s-i*R)factor(s-i*R);
 if(!B||!holes.length)continue;
 for(let i=1;i<=8;i++){
 const h=holes[0], M=holes.map(j=>j*i);
 if(h!==i&&M.every(x=>x%h===0&&x/h>=1&&x/h<=8))
 out.push({C,R,D,B,holes,ratio:[h,i]});
 }
}
return {max,sing,exc:[...exc].sort((a,b)=>a-b),good:[...good.values()],out};
}
function pow(a,n,p){let z=1;for(;n;n=Math.floor(n/2),a=a*a%p)if(n%2)z=z*a%p;return z}
const t=run();
if(t.sing||t.good.length!==28||t.out.length!==7||t.exc.at(-1)!==1303)throw Error("template census");
if(t.exc.some(p=>p>64&&p%8===1&&new Set(A.map((_,i)=>pow(i+1,(p-1)/8,p))).size===8))throw Error("exception");
for(const [c,r,d] of t.good)if(new Set(A.map(([a,b])=>(a*c+b*d)/r).filter(k=>Number.isInteger(k)&&k>=1&&k<=8)).size!==4)throw Error("hole count");
const rows=t.out.filter(x=>x.R!==-8), p=3617, m=(p-1)/8;
const one=rows.filter(x=>pow((x.R+p)%p,m,p)===pow(x.B,m,p));
if(one.length!==1||one[0].C!==-48||one[0].D!==25)throw Error("3617");
```
