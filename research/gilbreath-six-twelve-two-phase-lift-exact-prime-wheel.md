# The 6/12 alphabet admits a binary two-phase lift, but the prime wheel stops it at seven sites per phase

This answers the alphabet challenge for the [strict two-phase lift](https://github.com/eliottcassidy2000/math/blob/bba23ec0e5b0d04b8a8681889213b2b550c9712b/research/gilbreath-two-tape-simultaneous-dyadic-chamber-lift.md) in a distinct, **nonstrict** sense. Keep both demanded depth-two rows exactly, installed at output depth four, and require output gaps 6 or 12. No choice of the strict opening signs is imposed: in fact, no nontrivial strict lift in this alphabet is possible (a strictly positive second row would be all 6, giving a zero third row). Nevertheless the nonstrict lift has a sharp finite solver.

Let e mark the 12s in the output gap word. In units of 6 every positive-depth row after the first is binary, so each fold is XOR of adjacent bits. With Δ=1+E on bits, D^k(output)/6=Δ^(k−1)e for k≥2. If c=Δe is the output's second row, then its fourth row is (1+E²)c. Hence the prescribed two input depth-two rows, in units of 6, independently determine the two parity strands of c by first-order XOR integration, with one free bit each. The final integration Δe=c has one more free bit. **Exactly eight** gap words meet the prescribed fourth row. All later even-depth comparisons automatically split into the respective input phases, since Δ²=1+E². Given any pair, the exact least formal span is 6(2n−1+minimum Hamming weight of e over the eight), for n input sites per phase.

## Exact wheel obstruction

Use the [known four-exception menus](https://github.com/eliottcassidy2000/math/blob/b5398ec63e88cd44aa00d6a70f9f9fe261cf75e8/research/fermat-gilbreath-blind-cubic-apex-12-13-14-and-ten-trillion-sieve.md): each input itself is admissible as a prime tuple and has at most four 12s. **No pair of such inputs of length n≥8 can be lifted inside the 6/12 alphabet with an admissible output.** There is no bound on the number of output 12s in this obstruction. At n=7 exactly 12 ordered phase pairs admit an output, with one admissible output each. The least span is 102, attained by source masks 5 and 45 at offsets (0,6,12,18,30,36,42,48,60,72,78,90,96,102). Admissible does not mean these are demonstrated consecutive primes.

The n=8 census suffices at all higher widths by restricting to the first eight sites in each input and the first sixteen output sites. A locally admissible full tuple has locally admissible prefixes, and folding uses only the preceding finite input cone, so the prescribed rows restrict. Specifically, among the published n=12–14 menus there are 672 ordered-pair/choice cases. Of those, 671 are obstructed already mod 5. The sole case passing mod 5 (masks 564,354, integration seeds 1,1,1) covers all residues mod 7. Without the prime wheel the minimum over the menus is four long gaps and spans 162,174,186 respectively. That quantitative difference is from congruences, not from strictness or our choice of a lifting construction.

## Exact finite replay

```js
const menu={12:[141,282,354,564,708,785,1094,1416],13:[282,564,708,1416],14:[564,1416]}, P=[2,3,5,7,11,13,17,19,23];
const diff=a=>a.slice(1).map((x,i)=>x^a[i]), I=(a,b)=>a.flatMap((x,i)=>[x,b[i]]);
const integrate=(a,b)=>{let r=[b];for(const x of a)r.push(r.at(-1)^x);return r;};
const bits=(m,n)=>Array.from({length:n},(_,i)=>m>>i&1);
function solve(n,a,b){const x=diff(bits(a,n-1)),y=diff(bits(b,n-1)),R=[];
 for(let i=0;i<=1;i++)for(let j=0;j<=1;j++)for(let k=0;k<=1;k++){
  const c=I(integrate(x,i),integrate(y,j)),e=integrate(c,k),off=[0];for(const v of e)off.push(off.at(-1)+6*(1+v));
  const actual=diff(diff(diff(e)));if(actual.join()!==I(x,y).join())throw Error("operator");
  const f=P.find(p=>new Set(off.map(a=>a%p)).size===p)??0;
  R.push({i,j,k,f,off,e,w:e.reduce((s,x)=>s+x,0),span:off.at(-1)});
 }return R;}
function allowed(n){
 const A=[];
 for(let m=0;m<1<<(n-1);m++){
  const e=bits(m,n-1);if(e.reduce((s,x)=>s+x,0)>4)continue;
  const x=[0];for(const v of e)x.push(x.at(-1)+6*(1+v));
  if(P.every(p=>new Set(x.map(y=>y%p)).size<p))A.push(m);
 }
 return A;
}
for(const [n,k,w] of [[7,12,4],[8,0,null]]){
 const A=allowed(n),R=A.flatMap(a=>A.flatMap(b=>solve(n,a,b).filter(v=>!v.f)));
 if(R.length!==k||(k&&Math.min(...R.map(v=>v.w))!==w))throw Error("width");
}
let fail={};
for(const [n,A] of Object.entries(menu)){
 let best=Infinity;
 for(const a of A)for(const b of A)for(const v of solve(+n,a,b)){
  fail[v.f]=(fail[v.f]??0)+1;best=Math.min(best,v.w);
 }
 if(best!==4)throw Error("span");
}
if(fail[5]!==671||fail[7]!==1||fail[0])throw Error("wheel");
```
