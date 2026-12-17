# The first square-rival gate on the two length-71 cylinders

Fix either of the [two earliest actual 5/13 ordinary-join cylinders](https://github.com/eliottcassidy2000/math/blob/4061f001fdf255b38b2eb9caf02b41e5b582ca74/research/ramanujan-collatz-first-double-square-shared-fresh-joins-at-71.md). Write v for the branch-12 parameter. Neither landing 5 nor landing 13 can have a smaller fresh **square** rival through inverse length **72** on either cylinder. The implication does not require the square chords or the narrower dyadic corridor, so it applies there too. The existing **ordinary** rivals are unaffected.

| v mod 3^28 | Landing | First possible odd-square suffix OEO | First word still passing the stated local screen |
|---:|---:|---:|---:|
| 693064755647 | 5 | 73 | 78 |
| 693064755647 | 13 | 79 | >80 |
| 7208444259323 | 5 | 73 | 73 |
| 7208444259323 | 13 | 73 | 80 |

The local screen checks endpoint square residues at 8 and at 3 when fixed, and simultaneously checks both chords and the endpoint at primes through 997 and squares of primes from 5 through 97. It is only a necessary screen. On the second cylinder the length-74 landing-5 word also fails at 2099: its endpoint and chord 5 are proportional by a nonsquare; at their joint zero chord 13 is a nonsquare.

## A responsive coordinate for the length-73 line

The sole surviving length-73 word, on the second cylinder and at landing 5, reads the *same* seed x via
```
R = (295147905179352825856 x − 295902561189381223373) / 328256967394537077627.
```
Here A=295147905179352825856=2^68 and D=328256967394537077627=3^43. The original cylinder fixes x modulo 3^42; requiring R integral fixes one more ternary digit. With that digit fixed, R itself is a full ternary register on the genuine 5/13 ray: solving the integrality congruence and then advancing the normalized seed one digit advances R by a unit. The [exact marked ternary isometry](https://github.com/eliottcassidy2000/math/blob/4ef9aff4d40a20f854f57912223495b5f86aa96d/research/collatz-branch12-double-square-chords-exact-ternary-register.md) and the [full dyadic root register](https://github.com/eliottcassidy2000/math/blob/881cf35401ac01c727a56b66ac2c2b1c644f88c5/research/collatz-depth64-all-9365-pin12-words-and-sharp-71-double-square-joins.md) justify these projections on the marked ray, separately from solving the new square equation.

On the odd landing-13-root disk, write x=(8192β²−44143)/27875. Holding the required ternary refinement does not restrict the available dyadic digit. Since β² fills 1+8 Z₂, x fills the disk 23547+2^16 Z₂ and R fills its corresponding disk modulo 2^84. R is always 1 mod 8. Choosing the 2-adic square root z≡1 mod4 on that disk loses exactly one binary digit of precision: its z-disk is fixed modulo 2^83 and otherwise full. Equivalently, for β in a fixed class mod 4, the gain in v₂(R(β)−R(β′)) over v₂(β−β′) is 82, and the gain for the chosen z is 81. Thus the root, the squared value, and the normalized responsive coordinate are three distinct reads. None proves that R is an integer square.

The remaining integer gate introduces z on the same chord ray by
```
27875 D z² − 8192 A β² = 27875 C − 44143 A,  C=−295902561189381223373.
```
It must be solved jointly with 27875 a²−28928β²=−81837 and the marks. No second fresh-join condition should be charged for two already-certified words, but the new length-73 word does impose the extra ternary digit. On the four existing earliest ordinary words, trailing odd-inverse runs have lengths 10,7,7,4, so their sources are −1 mod 16 by the exact inverse relation R+1=(2/3)^k(y+1); none of those particular sources is square.

## Exact finite replay

An odd square rival is 1 mod 8, forcing the last three inverse letters OEO: the parent of an odd square under O must be twice an odd number, and O produces odd while E produces even. An even-square rival can be shortened by stripping trailing EE pairs, preserving freshness and strict smaller height until an odd square remains. A word consisting only of E steps cannot be smaller at either landing. Lengths one and two are already too large, because both landings exceed x and freshness requires initial E.

Use the exact inverse search and orbit-free modular arithmetic in the [through-56 screen](https://github.com/eliottcassidy2000/math/blob/e160ab85af47ba9c22ca821231ffc0f573ce20fc/research/collatz-landing5-square-source-with-chord13-excluded-through56.md), keeping the code defining run and not its outer loop. Make the initial seed variable and progression constant depend on the chosen cylinder:
```js
const n0=1019n+512n*3n**14n*12n+8192n*3n**14n*V, G=8192n*3n**42n;
```
Record each row of the recursion even if it has no hits, and define run inside the outer loop over V below (or pass V as an argument), with run using those n0,G. Then run the local checks below. The original prune is valid because an O inverse is no larger than an E inverse on positive input, so completing with unrestricted O gives a lower height bound; the integrality prune only removes impossible cylinders. The square comparisons in the local pass use congruences of the form denominator times a square, not independent residue choices for the three affine forms.

```js
const mod=(x,m)=>(x%m+m)%m;
function prime(n){for(let i=2;i*i<=n;i++)if(n%i===0)return false;return n>1;}
const pp=Array.from({length:997},(_,i)=>i+1).filter(p=>p>=5&&prime(p));
const tests=pp.flatMap(p=>p<100?[p,p*p]:[p]).sort((a,b)=>a-b).map(n=>{
 const S=[...new Set(Array.from({length:n},(_,i)=>i*i%n))];
 const A=new Set(S.map(s=>32*s%n)),B=new Set(S.map(s=>8192*s%n));
 return [n,Array.from({length:n},(_,x)=>x).filter(x=>A.has((113*x+85)%n)&&B.has((27875*x+44143)%n)),S];
});
function analyze(V,rows){
 const X0=1019n+512n*3n**14n*12n+8192n*3n**14n*V,W=8192n*3n**42n;
 const gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a;
 const reports=[];
 for(const q of rows)for(const [j,L,h,w,a,b,c,A0,C0,D0] of q.hits){
  let [A,C,D]=[BigInt(A0),BigInt(C0),BigInt(D0)];const d=gcd(gcd(A,C),D);A/=d;C/=d;D/=d;
  let i=1n;while(mod(i*D,8n)!==1n)i++;
  const r2=mod(i*(A*X0+C),8n);
  const r3=(A*W)%(3n*D)===0n?mod((A*X0+C)/D,3n):null;
  let proof=null;
  if(r2!==1n)proof=[8,Number(r2)];
  else if(r3===2n)proof=[3,2];
  else for(const [q,Z,S] of tests){const p=BigInt(q),a=Number(mod(A,p)),c=Number(mod(C,p)),d=Number(mod(D,p)),B=new Set(S.map(s=>d*s%q));
   if(!Z.some(x=>B.has((a*x+c)%q))){proof=[q];break;}}
  reports.push([j,L,w,A.toString(),C.toString(),D.toString(),proof]);
 }return reports;
}

const bills=[];
for(const V of [693064755647n,7208444259323n]){
 const C=run(A0[0][0],[5,13],3,80),L=analyze(V,C);
 for(const j of [5,13]){
  const S=L.filter(x=>x[0]===j),F=S.find(x=>!x.at(-1));
  bills.push([String(V),j,S[0]?.[1],F?.[1]??null]);
 }
 const h=L.filter(x=>x[0]===5&&x[1]===74)[0];
 const p=2099n, [A,C0,D]=h.slice(3,6).map(BigInt);
 if(V===7208444259323n){
  const sq=new Set(Array.from({length:Number(p)},(_,i)=>mod(BigInt(i)**2n,p)));
  const q=(n,d)=>{let u=1n;while(mod(d*u,p)!==1n)u++;return mod(n*u,p);};
  for(let x=0n;x<p;x++)if(sq.has(q(113n*x+85n,32n))&&sq.has(q(27875n*x+44143n,8192n))&&sq.has(q(A*x+C0,D)))throw Error("2099");
 }
}
if(JSON.stringify(bills)!=='[["693064755647",5,73,78],["693064755647",13,79,null],["7208444259323",5,73,73],["7208444259323",13,73,80]]')throw Error(JSON.stringify(bills));
```

Archive routes: [the residue-tree precision ledger](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/residue-tree-precision/README.md) suggested normalizing before a read; [the exact Pell-cycle obstruction](https://github.com/eliottcassidy2000/math/blob/1df3f1ee0f057014879f198803c008a23ae0598c/research/collatz-65-first-shared-square-chords-integral-pell-obstruction.md) keeps full integer solvability separate from local gates; [the three-digit trace lift](https://github.com/eliottcassidy2000/math/blob/dd3c16c0e1c1d05a1fa292fef8b79d6814be5f75/research/collatz-8191-square-sharp-degree312-three-digit-lift.md) distinguishes preserving a label from preserving the coordinate. The smallest surviving length is a local-search frontier, not a square-rival witness.

## Follow-up: a three-prime bank excludes all square rivals through 80 on the named ray

[Hardy's stationary seed ledger](https://github.com/eliottcassidy2000/math/blob/90b505bf80d8f515a806b03fc23de5a07063308b/research/hardy-collatz-71-shared-join-square-source-extensions-through-15.md) holds on the specific integral 5/13 ray used for all corridor words. Intersect it with the all-word scan above, rather than just scanning descendants of the four displayed joins. Exactly 47 formal words across both cylinders and both landings survive the free local tests through 80. **All 47 are excluded on this named ray by the stationary primes 13, 47, 59.** Among the 21 published stationary primes this three-prime bank is the unique minimum. Across other integral rays the earlier, orbit-free qualifications still apply.

In particular the length-73 word on the second cylinder equals its displayed length-71 landing-5 word followed by EO. The ternary and dyadic coordinates above are fully responsive, but on this named ray x≡11 mod 13 and the length-73 endpoint is 8 mod 13, a nonsquare. The favorable local root disk at 2 and free register at 3 do not bypass the ordinary stationary prime.

For the replay, accumulate both results of `analyze(V,C)` in `report` and retain all rows with a null final field. Import the 21 (prime,seed) entries from Hardy's pinned ledger (its replay verifies them against the marked norm and unit). Then:

```js
const modp=(a,p)=>(a%p+p)%p;
const live=report.filter(t=>t.at(-1)===null);
const bank=entries.map(([p,x])=>[BigInt(p),BigInt(x),new Set(Array.from({length:p},(_,i)=>BigInt(i*i%p)))]);
const masks=live.map(([, , ,aa,bb,dd])=>{
 const [a,b,d]=[aa,bb,dd].map(BigInt);
 return bank.reduce((m,[p,x,S],i)=>{
  let u=1n;while(modp(d*u,p)!==1n)u++;
  return S.has(modp((a*x+b)*u,p))?m:m|1<<i;
 },0);
});
const covered=m=>masks.every(v=>m&v);
const ans=[];
for(let i=0;i<bank.length;i++)for(let j=i+1;j<bank.length;j++){
 if(covered((1<<i)|(1<<j)))throw Error("two primes");
 for(let k=j+1;k<bank.length;k++)if(covered((1<<i)|(1<<j)|(1<<k)))ans.push([i,j,k].map(t=>String(bank[t][0])).join());
}
if(live.length!==47||ans.join(";")!=="13,47,59")throw Error("named orbit frontier");
```
