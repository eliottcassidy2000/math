# Eight-plane configuration: the quadric-net denominator fails E1 through degree fourteen

**Partial obstruction, not a certificate.** For the exact [eight-plane input](https://github.com/hodge-computer/sextics/blob/83fbf5c9a0afe9136ce4f1ed324d085a2c899bd0/data/eight-plane-configuration/instance.rec), let Q_i=X_i²+Y_i². There is no nonzero degree-r homogeneous polynomial P in those three quadrics with A·P(Q) in the Jacobian ideal J(F) when 0≤r≤7. Thus a denominator in this subring of ambient degree at most fourteen fails even the first normalized equation, allowing **all** numerator coordinates and arbitrary characteristic-zero coefficients. This does not rule out arbitrary degree-seven denominators or denominators outside the subring. We do not test E2.

[E1 in the upstream exact certificate guide](https://github.com/hodge-computer/sextics/blob/83fbf5c9a0afe9136ce4f1ed324d085a2c899bd0/docs/01-certificates.md#one-denominator-and-the-normalized-equations) requires A·D=Σ N_i ∂_i F at q=1. The [existing public degree bound](https://github.com/hodge-computer/sextics/discussions/176) excludes all D of degree at most six by methods that also use the second equation. [Euler's low-degree pencil check](https://github.com/eliottcassidy2000/math/blob/423f79dc7f321ddc24d0bce37b4ad20484653560/research/hodge-eight-plane-pencil-denominator-obstruction.md) uses E1 at ambient degrees two and four. The new exclusions here are the degree-eight, ten, twelve and fourteen rows for arbitrary sums of monomials in the three quadrics, not just products of their linear combinations. The mod-5 starting point overlaps [Lagrange's higher-digit lift approach](https://github.com/eliottcassidy2000/math/blob/00d3fbaab47bd71be0a4ae9cfa94ad82381864e2/research/hodge-eight-plane-mod25-koszul-invariant-lift.md); the restricted denominator family here is different.

## Exact computation over the 5-local integers

Every coefficient denominator in the fixed record is a 5-adic unit. Check directly that G_i=∂_i F/6 is z_i^5 modulo five, where z lists the six coordinates. The quotient by the six G_i has the monomials with every exponent <5 as a basis in each homogeneous degree over Z_(5). In fact their reductions are a basis modulo five, so they generate by Nakayama. Their cardinality equals the dimension over Q: the Fermat reduction is smooth, hence the source sextic is smooth (a generic singular point would specialize by properness), and both six-element homogeneous gradient sequences are regular and have the same Hilbert series. A surjection from the stated free basis onto the homogeneous quotient is then an isomorphism: its kernel is a rank-zero submodule of a free module.

For precision 5^j, replace any occurrence z_i^5 by −(G_i−z_i^5). This gains one factor of five each time; truncating after j such replacements is exact. Unique coordinates in the basis follow from the preceding argument, independent of the choice of variable to reduce. Compute the columns for A Q_0^i Q_1^j Q_2^k, i+j+k=r. At each precision layer pivot on every available unit entry, clear its row in all other columns, and then divide the residual matrix by five. This reports the number of invariant factors of each 5-adic valuation below the chosen precision. A full count proves characteristic-zero injectivity; a missing pivot at the current precision is not called a kernel over Q.

| r | Ambient degree | Columns | Valuation 0 | Valuation 1 | Valuation 2 | Valuation 3 |
|---:|---:|---:|---:|---:|---:|---:|
| 0 | 0 | 1 | 1 | 0 | 0 | 0 |
| 1 | 2 | 3 | 2 | 1 | 0 | 0 |
| 2 | 4 | 6 | 3 | 3 | 0 | 0 |
| 3 | 6 | 10 | 4 | 6 | 0 | 0 |
| 4 | 8 | 15 | 5 | 9 | 1 | 0 |
| 5 | 10 | 21 | 4 | 12 | 5 | 0 |
| 6 | 12 | 28 | 3 | 13 | 9 | 3 |
| 7 | 14 | 36 | 2 | 12 | 13 | 9 |

The degree-twelve block is already undecided if one stops modulo 125: three directions survive into the fourth digit. A plain rank check mod five sees only three of the 28 columns, and only two of the 36 degree-fourteen columns.

An E1-only injection cannot extend to degree sixteen: the parity-odd degree-22 Jacobian component is dual to the parity-odd degree-2 component by the degree-24 even socle. That component has dimension nine, spanned by X_iY_j. There are 45 degree-eight monomials in the three quadrics, and the exact computation already attains rank nine modulo 25 (one unit pivot and eight valuation-one pivots). Thus exactly 36 independent degree-sixteen denominator candidates satisfy E1. The calculation proves no E2 claim about them. This identifies degree sixteen as the first candidate degree in this family, not a certificate.

## Standalone replay (Node.js)

Pass the exact pinned instance.rec as the first command-line argument. The six exponents are packed in base 32; all monomials in this replay have degree ≤22, so no coordinate can carry into the next packed slot. Coefficients and products are exact small integers.

```js
const src = require('fs').readFileSync(process.argv[2], 'utf8');
const got = (function(src){

const P=625; const z=["X0","X1","X2","Y0","Y1","Y2"],B=z.map((_,i)=>32**i),e=(m,i)=>Math.floor(m/B[i])%32,md=(x,p)=>((x%p)+p)%p;
const add=(a,k,x,p)=>{const c=md((a.get(k)||0)+x,p);if(c)a.set(k,c);else a.delete(k)};
const inv=(x,p)=>{for(let y=1;y<p;y++)if(md(x*y,p)===1)return y;throw Error("bad denominator")};
const f=new Map();const raw=src.split("F:")[1].split("\nA:")[0].replace(/\s/g,"");
for(const t of raw.match(/[+-]?[^+-]+/g)){const [u,v]=t.split("/");let h=u.match(/^[+-]?\d+/);const coeff=h?+h[0]:u.startsWith("-")?-1:1;let hkey=0;for(let i=0;i<6;i++){const m=u.match(new RegExp(z[i]+"(?:\\*\\*(\\d+))?"));if(m)hkey+=B[i]*(m[1]?+m[1]:1);} add(f,hkey,coeff*inv(+(v??1),P),P)}
const normal=(m)=>B.every((_,i)=>e(m,i)<5); const g=[];
for(let i=0;i<6;i++){let a=new Map();for(let [m,c] of f)if(e(m,i))add(a,m-B[i],c*e(m,i)*inv(6,P),P);add(a,5*B[i],-1,P);if([...a.values()].some(v=>v%5))throw Error("not Fermat mod 5");g.push([...a]);}
const mp=(a,b)=>{let c=new Map();for(let [m,x] of a)for(let [n,y] of b)add(c,m+n,x*y,P);return c};
const cache=new Map();
function nf(m,p){const key=m*16+[1,5,25,125,625].indexOf(p);if(cache.has(key))return cache.get(key);let i=B.findIndex((_,i)=>e(m,i)>=5);let o=new Map();if(i<0)o.set(m,1);else if(p>5)for(let [n,h] of g[i]){if(h%p)for(let [k,v] of nf(n+m-5*B[i],p/5))add(o,k,-h*v,p);}cache.set(key,o);return o;}
const red=(a)=>{let c=new Map();for(let [m,v] of a)for(let [k,h] of nf(m,P))add(c,k,v*h,P);return c;};
function unusedRank(arr){const bank=new Map();let r=0;for(let a of arr){let m=new Map(a);while(m.size){let k=Math.min(...m.keys()),v=m.get(k);if(!bank.has(k)){for(let [x,y] of m)m.set(x,md(y*inv(v,5),5));bank.set(k,m);r++;break;}for(let [x,y] of bank.get(k))add(m,x,-v*y,5);}}return r}
let Q=B.slice(0,3).map((b,i)=>new Map([[2*b,1],[2*B[i+3],1]])),A=3*(B[0]+B[3]);let pow=Q.map(a=>{let out=[new Map([[0,1]])];for(let i=1;i<=8;i++)out.push(mp(out[i-1],a));return out});

const out=[];const piv=(arr)=>{let p=P, rr=[];for(;p>1;p/=5){let r=0;for(;;){let j=arr.findIndex(c=>[...c.values()].some(x=>x%5));if(j<0)break;let [v]=arr.splice(j,1);let [key,coef]=[...v].find(([k,x])=>x%5);const y=inv(coef,p);for(let [k,x] of v)v.set(k,md(x*y,p));for(let c of arr){let f=c.get(key)||0;if(f)for(let [k,x] of v)add(c,k,-f*x,p);}r++;}rr.push(r);for(let c of arr)for(let [k,v] of c)c.set(k,v/5);}return rr};
for(let r=0;r<=8;r++){let arr=[];for(let i=0;i<=r;i++)for(let j=0;j<=r-i;j++){let k=r-i-j;arr.push(red(mp(mp(mp(pow[0][i],pow[1][j]),pow[2][k]),new Map([[A,1]]))));}out.push([r,arr.length,piv(arr)]);}
return out;
})(src);
console.log(JSON.stringify(got));
const want=[[0,1,[1,0,0,0]],[1,3,[2,1,0,0]],[2,6,[3,3,0,0]],[3,10,[4,6,0,0]],[4,15,[5,9,1,0]],[5,21,[4,12,5,0]],[6,28,[3,13,9,3]],[7,36,[2,12,13,9]],[8,45,[1,8,0,0]]];
if (JSON.stringify(got)!==JSON.stringify(want)) throw Error('valuation-layer mismatch');
```

The [split Witt bad-prime example](https://github.com/eliottcassidy2000/absolute-shtuka/blob/4902f538c034c96633d911aee2f9a94756ff6a66/sources/project11-affine-bad-prime-witt-activation.md) motivated testing successively activated directions, rather than abandoning the singular first rank. The [marked lattice atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-integral-lattice/README.md) explains why the same fixed integral frame must carry all layers. The [tournament signed-square bank](https://github.com/eliottcassidy2000/math/blob/b363e3c70ccb1e380d29283914c22d82c0ea4b63/research/tournament-signed-square-bank-one-top-dyadic-bit.md) is an independent reminder that a missing top direction is one specific linear read, not a license to count every omitted digit as independent. Nothing has been submitted upstream.
