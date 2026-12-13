# The arithmetic fiber of the 78,557 marked Rule 90 evolution

This sharpens the [explicit arithmetic shadow](https://github.com/eliottcassidy2000/math/blob/1d7f2f2a69af73169dbffe4a9a0c2450ff384133/research/petersen_physical_cycles_pollock_ternary_and_rule90_loss_20261213.md) and uses the [marked operator atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/2430e8d915adfb9c5af918bc0c322303adcd490c/abstract-concepts/moore-petersen-fermat-pollock-sierpinski-marked-register.md). The read uses the seven Selfridge primes 3,5,7,13,19,37,73 marked with binary-pair XOR colors 1,1,2,1,2,2,2. As in the source, optional prime 109 has zero color. This classifies aliases for this specified observation, not all possible Sierpiński covers.

| First time of agreement with 78,557 | Odd residue classes mod 140,100,870 | Least positive non-covering alias in the specified bank |
|---|---:|---:|
| time zero | 1 | none |
| time one | 12 | 13,690,857 |
| time two (and all later) | 30 | 4,350,799 |

**Exact residue description.** At time one the residues of k at 3 may be arbitrary and k modulo 5 is 2 or 3. For the remaining primes (7,13,19,37,73), the residues must be one of
`(5,11,8,6,72)` or `(3,11,11,6,9)`.
At time two the same two tails survive, but the residue mod 5 is arbitrary. Only the original 78,557 residue class gives an actual cover. Among all false aliases at time two, the minimum number of uncovered phases is four, so even adding prime 109, of order 36, cannot turn any of them into a cover within the augmented bank. An external prime outside those banks is not tested.

**Completeness.** A candidate multiplier affects each prime mark only through its residue modulo that prime. On each prime separately, group residues by their image at the specified time. Since Rule 90 and the color addition are linear, two disjoint bank halves must XOR to the target image. The exact join below gives the two tuples, then CRT gives one odd representative for every result (the seven-prime product is 70,050,435). A nonzero mark has period dividing 36, so the uncovered phases are checked over one period. The orbit fiber stops growing after time two: the kernel of (S+S⁻¹)² is the four-periodic space, and the kernel of every higher power is the same by X³⁶−1=(X⁹−1)⁴ in characteristic two. On that ring the factor X+1 occurs to multiplicity four, and S+S⁻¹=x⁻¹(x+1)²; there is no other vanishing factor.

```js
function census(time){
const P=[3,5,7,13,19,37,73],C=[1,1,2,1,2,2,2],W=(1n<<36n)-1n;
function one(x){return (((x<<1n)|(x>>35n))^((x>>1n)|(x<<35n)))&W;}
function T(x){for(let j=0;j<time;j++)x=one(x&W)|(one(x>>36n)<<36n);return x;}
function atom(j,r){let m=0n,p=P[j],a=1;for(let i=0;i<36;i++,a=2*a%p)if((r*a+1)%p===0){
m^=BigInt(C[j]&1)<<BigInt(i);m^=BigInt(C[j]>>1)<<BigInt(i+36);
}return T(m);}
const target=P.reduce((x,p,j)=>x^atom(j,78557%p),0n);
const D=P.map((p,j)=>{const M=new Map;for(let r=0;r<p;r++){
const x=atom(j,r);if(!M.has(x))M.set(x,[]);M.get(x).push(r);}return [...M];});
function table(L){let A=[[0n,[]]];for(const d of L)A=A.flatMap(([x,R])=>d.map(([y,r])=>[x^y,[...R,r]]));return A;}
const L=new Map;
for(const [x,R] of table(D.slice(0,4))){if(!L.has(x))L.set(x,[]);L.get(x).push(R);}
const rows=table(D.slice(4)).flatMap(([x,R])=>(L.get(x^target)??[]).map(S=>[...S,...R]));
let lifts=[];
for(const row of rows){let X=[0],m=1;
for(const [j,p] of P.entries()){let u=1;while(m*u%p!==1)u++;
X=X.flatMap(x=>row[j].map(r=>x+m*((((r-x)*u%p)+p)%p)));m*=p;}
lifts.push(...X.map(x=>x%2?x:x+m));}
lifts.sort((a,b)=>a-b);
function dark(k){const R=[];for(let i=0;i<36;i++)if(!P.some(p=>(BigInt(k)*(1n<<BigInt(i))+1n)%BigInt(p)===0n))R.push(i);return R;}
return {rows,lifts,covered:lifts.filter(k=>!dark(k).length),firstFalse:lifts.find(k=>dark(k).length),minDark:Math.min(...lifts.map(k=>dark(k).length).filter(Boolean))};
}
const a=[0,1,2,3].map(census);
if(a.map(t=>t.lifts.length).join()!=="1,12,30,30"||
   a.map(t=>t.covered.join()).some(s=>s!=="78557")||
   a[1].firstFalse!==13690857||a[2].firstFalse!==4350799||
   a[2].minDark!==4)throw Error("arithmetic shadow");
console.log(a);
```

## Optimal sidecar bits and actual prime terms

From time one, **3** fixed original scalar cell bits recover the whole marked seed among its **8** possibilities. From time two, **5** fixed bits recover it among **22** possibilities. These meet the cardinality lower bounds. However there are 12 and 30 arithmetic classes respectively: even the full two-color seed cannot tell all multiplier classes apart. Testing *coverage* rather than recovering the seed needs exactly 3 and 4 original raw bits respectively. Scan the two channels at the first four sites: within a trace fiber differences are four-periodic, so later sites offer no new type of raw bit. In bit order (site 0 channel 1, site 0 channel 2, site 1 channel 1, …), reconstruction masks are 7 and 87, and classification masks are 7 and 23.

The least aliases really do fail to be Sierpiński numbers, not merely fail this bank: 13,690,857·2^10+1 = 14,019,437,569 is prime; 4,350,799·2^22+1 = 18,248,573,648,897 is prime. Trial division up to the square roots certifies both.

```js
const Bp=[3,5,7,13,19,37,73],Bc=[1,1,2,1,2,2,2];
function color(k,i){return Bp.reduce((s,p,j)=>
 (BigInt(k)*(1n<<BigInt(i))+1n)%BigInt(p)===0n?s^Bc[j]:s,0);}
function mask4(k){return [0,1,2,3].reduce((b,i)=>b|(color(k,i)<<(2*i)),0);}
function pc(n){let k=0;while(n){k++;n&=n-1;}return k;}
for(const [t,ns,ri,ci,rm,cm] of [[1,8,3,3,7,7],[2,22,5,4,87,23]]){
 const W=[...new Set(census(t).lifts.map(mask4))], target=mask4(78557);
 const reconstruct=m=>new Set(W.map(w=>w&m)).size===W.length;
 const classify=m=>W.filter(w=>(w&m)===(target&m)).length===1;
 if(W.length!==ns||!reconstruct(rm)||!classify(cm))throw Error("probe certificate");
 for(let m=0;m<256;m++)if((pc(m)<ri&&reconstruct(m))||(pc(m)<ci&&classify(m)))
    throw Error("probe lower bound");
}
for(const [k,e] of [[13690857,10],[4350799,22]]){
 const n=k*2**e+1;
 for(let d=3;d*d<=n;d+=2)if(n%d===0)throw Error("composite witness");
}
```
