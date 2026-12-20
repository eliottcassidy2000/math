# The 24 nineteen-prime Brier progressions avoid prime powers on four rays

For every positive representative k of each of the 24 reduced CRT progressions in [Hadamard's fixed-family optimum](https://github.com/eliottcassidy2000/math/blob/38fa2ed7d7ba18f46363f742c69eea85ea4b6b20/research/brier240-fixed-template-global-nineteen-guard-optimum.md) and every n≥1, none of
```
|k−2^n|, k+2^n, k·2^n−1, k·2^n+1
```
is a prime power, including exponent one. **No extra congruence is needed for these 24 unshifted progressions.** The claim is for the fixed phases, not every CRT sign lift or translate, and not unrestricted minimality. This differs from [Neményi's much larger family of translated obstinate progressions](https://github.com/eliottcassidy2000/math/blob/ed388b31a63121270c4550d9753fdce807018b8d/research/nemenyi-brier240-obstinate-primes-translated-nineteen-guard.md).

## The second register

The multiplicative cover gives divisors for k·2^n±1. Reflect each exponent phase n↦−n modulo 240 to get divisors for k±2^n. Where two distinct bank primes divide the expression it cannot be a pure prime power. If exactly one bank prime q divides it, any prime-power equality must have base q. For the additive rays test both signs ε of the proposed equality k±2^n=ε q^j, j≥1. In the positive multiplicative rays only ε=+1 is needed.

Every guard's doubling period divides 240. Reduce a proposed equality at some other p in the same bank. After removing ε, its residue must lie in the finite orbit ⟨q mod p⟩. A single residue outside such an orbit disproves the equality for every j≥1. Across the 24 phase arrangements, the same five bank primes suffice as those secondary probes for all four rays:
```
3, 7, 31, 151, 1321.
```
The replay checks 13,568 additive/sign hypotheses and 6,784 multiplicative hypotheses at singly guarded phases, with none surviving.

Among the sixteen common bank primes at most 1321, these five are also the **unique** minimum for the proof menu in which one modulus must individually refute each candidate. The inclusion-minimal additive sets of available refuters are
```
{7,61,241}, {1321}, {7,17,61,331,673}, {7,13,97,241},
{13,151}, {151,241}, {31}, {3}.
```
The three singleton sets force 1321,31,3. With two remaining slots, choosing 13 to cover {13,151} would force 241 for {151,241}, leaving the third clause uncovered. So 151 is forced at size five. The one remaining prime then has to be 7 (the intersection of the first, third, and fourth clauses). These same five cover the multiplicative cases. This lower bound does not apply to proofs that combine several individually compatible residues, or that use other moduli.

## Archive transfer

The [repunit column ledger](https://github.com/eliottcassidy2000/math/blob/5bb534e6cb16c0c35401414a1089bf18765aee76/05-knowledge/results/prime_quartet_27_41_marked_1009_repunit_20261208.md) distinguishes modular order from marked phase; the [Golay alias comparison](https://github.com/eliottcassidy2000/math/blob/5bb534e6cb16c0c35401414a1089bf18765aee76/05-knowledge/results/ramanujan_binary_golay_89_cell_associativity_six_mark_torsion_20261212.md) distinguishes modular compatibility from integer equality; and the [fixed-support Gaussian calculation](https://github.com/eliottcassidy2000/math/blob/6817e646015f0bd2c1da926d9ef12aeeeffcb124/research/heraclitus_generalized_fermat_fixed_support_gaussian_symmetry_20261212.md) keeps named places before passing to their unit values. Here the first register names the only possible prime base; the second compares its power orbit to an independent marked local residue. Singly guarded coverage need not be fragile for this stronger exclusion objective.

## Replay

The first routine generates and verifies the 24 reduced labelled families from the fixed-phase source. The second uses only the indicated small modular orbits, not a search for prime powers among unbounded terms.

```js
const R=(()=>{
const A=[[3,2,0,1],[7,3,null,1],[5,4,1,3],[31,5,null,2],[17,8,3,7],[11,10,5,0],[13,12,8,2],[151,15,null,9],[41,20,18,8],[241,24,7,19],[331,30,21,6],[61681,40,7,27],[61,60,26,56],[1321,60,14,44],[4562284561,120,78,18]];
const N=240,news=[[257,16],[97,48],[673,48],[4278255361,80],[394783681,240],[46908728641,240]],pool=news.slice(3),holes=[78,198];
const mod=(x,p)=>(x%p+p)%p;
function inv(a,m){let r=a,s=m,u=1n,v=0n;while(s){let q=r/s;[r,s]=[s,r-q*s];[u,v]=[v,u-q*v];}if(r!==1n)throw Error("inverse");return (u%m+m)%m;}
function pow(a,b,m){let r=1n;for(;b;b>>=1n,a=a*a%m)if(b&1n)r=r*a%m;return r;}
function crt(rows,mask){let k=1n,M=2n;for(let i=0;i<rows.length;i++)if(mask>>i&1){const [pp,d,r,s]=rows[i],p=BigInt(pp),x=r!==null?inv(pow(2n,BigInt(r),p),p):p-inv(pow(2n,BigInt(s),p),p);let h=modBig((x-k)*inv(M%p,p),p);k+=M*h;M*=p;}return [String(k),String(M)];}
const modBig=(x,p)=>(x%p+p)%p,pop=x=>{let n=0;while(x){x&=x-1;n++;}return n;};
function scan(rows){
 let C=[[],[]],hits=[],loss=Array(rows.length).fill(0);
 for(let s=0;s<2;s++)for(let e=0;e<N;e++){let m=0;for(let i=0;i<rows.length;i++)if(rows[i][2+s]!==null&&e%rows[i][1]===rows[i][2+s])m|=1<<i;if(!m)throw Error("hole");C[s][e]=pop(m);hits.push(m);if((m&(m-1))===0)loss[Math.log2(m)]++;}
 const clauses=[...new Set(hits)].filter(m=>!hits.some(z=>z!==m&&(m&z)===z));let mandatory=clauses.filter(m=>pop(m)===1).reduce((a,b)=>a|b,0),best=rows.length,sets=[];
 function go(m){if(pop(m)>best)return;let missing=clauses.filter(z=>!(z&m));if(!missing.length){let c=pop(m);if(c<best){best=c;sets=[];}if(!sets.includes(m))sets.push(m);return;}let z=missing.reduce((a,b)=>pop(a)<pop(b)?a:b);for(let i=0;i<rows.length;i++)if(z>>i&1)go(m|(1<<i));}
 go(mandatory);
 let keys=sets.map(m=>({mask:m,primes:rows.filter((_,i)=>m>>i&1).map(x=>x[0]),crt:crt(rows,m)}));
 return {rows,loss,mandatory:rows.filter((_,i)=>mandatory>>i&1).map(x=>x[0]),best,keys,J:C[0].filter((x,e)=>x>=2&&C[1][e]>=2).length,S:C[0].filter(x=>x>=2).length+C[1].filter(x=>x>=2).length,worst:Math.max(...loss),crt:crt(rows,(1<<rows.length)-1)};
}
let result=[];
for(const r16 of [7,15])for(const flip of [0,1]){
 const p48=r16===7?[15,47]:[23,39];if(flip)p48.reverse();
 for(let i=0;i<3;i++)for(let j=0;j<3;j++)if(i!==j){
  let rows=A.concat([[257,16,r16,(r16+8)%16],[97,48,p48[0],(p48[0]+24)%48],[673,48,p48[1],(p48[1]+24)%48]]);
  for(const [k,h] of [[i,78],[j,198]]){let [p,d]=pool[k],r=mod(h-d/2,d);rows.push([p,d,r,(r+d/2)%d]);}
  result.push(scan(rows));
 }
}
return result;})();
if(R.length!==24||R.some(z=>z.best!==19||z.mandatory.length!==19||
 z.rows.filter(r=>!z.mandatory.includes(r[0])).map(r=>r[0]).join()!=="61681"))throw Error("mandatory");
const min=R.flatMap(z=>z.keys).reduce((a,b)=>BigInt(a.crt[0])<BigInt(b.crt[0])?a:b);
if(min.crt[0]!=="6131565707098805362112548274034784407100793319781766953"||
 min.crt[1]!=="81420286716504233181663290937363683460661484001683589570")throw Error("minimum");
const small=[3,5,7,11,13,17,31,41,61,97,151,241,257,331,673,1321], chosen=[3,7,31,151,1321];
const norm=(x,p)=>(x%p+p)%p;
function pow2(n,p){let x=1n,u=2n,k=BigInt(n),q=BigInt(p);for(;k;k>>=1n,u=u*u%q)if(k&1n)x=x*u%q;return Number(x);}
const clauses=new Set(),count=[0,0];
for(const T of R){
 const k=BigInt(T.keys[0].crt[0]),rows=T.rows.filter(x=>T.mandatory.includes(x[0])),ps=rows.map(x=>x[0]);
 if(rows.some(([p,d])=>240%d!==0||pow2(d,p)!==1))throw Error("period");
 const c=ps.map(p=>Number(k%BigInt(p))), V=rows.map(([p,d])=>Array.from({length:240},(_,n)=>pow2(n%d,p)));
 const orbit=new Map();for(const q of ps)for(const p of small)if(q!==p){
  const a=q%p,X=new Set([1]);for(let t=a;t!==1;t=t*a%p)X.add(t);orbit.set(q+":"+p,X);
 }
 for(const mul of [0,1])for(const s of [-1,1])for(let n=0;n<240;n++){
  const val=ps.map((p,i)=>mul?Number((BigInt(c[i])*BigInt(V[i][n])+BigInt(s)+BigInt(p))%BigInt(p)):norm(c[i]+s*V[i][n],p));
  const f=ps.filter((_,i)=>!val[i]);if(!f.length)throw Error("cover");
  if(f.length!==1)continue;const q=f[0];
  for(const e of (mul?[1]:[-1,1])){
   const m=small.reduce((a,p,i)=>q!==p&&!orbit.get(q+":"+p).has(norm(e*val[ps.indexOf(p)],p))?a|1<<i:a,0);
   if(!chosen.some(p=>m>>small.indexOf(p)&1))throw Error([mul,s,n,e,q]);if(!mul)clauses.add(m);count[mul]++;
  }
 }
}
const minimal=[...clauses].filter(m=>![...clauses].some(q=>q!==m&&(q&m)===q));
const pc=x=>{let n=0;for(;x;x&=x-1)n++;return n;};let opt=[];
for(let s=1;s<1<<small.length;s++)if(pc(s)<=5&&minimal.every(m=>m&s))opt.push(small.filter((_,i)=>s>>i&1).join());
if(count.join()!=="13568,6784"||minimal.length!==8||opt.join()!==chosen.join())throw Error("census");

```

## The four mobile-order-40, eighteen-guard optima also qualify

Apply the identical residue test to [Lagrange's four eighteen-guard constructions](https://github.com/eliottcassidy2000/math/blob/2132d6c87268197fc92961df5ad21bfcab64834f/research/lagrange-brier240-mobile-order40-eighteen-guard-optimum.md), with 61681 moved to minus/plus phases 18/38. Each of those four CRT progressions avoids prime powers on all four rays as well. The extra census has 2,240 singleton additive/sign hypotheses and 1,120 multiplicative ones, none surviving. Remarkably the combined inclusion-minimal refuter sets here are the **same eight** as in the additive nineteen-guard table, so the five-prime secondary set remains sufficient and uniquely minimum in the same proof menu. With [Shannon's eighteen-guard lower bound for the complete period-240 prime bank](https://github.com/eliottcassidy2000/math/blob/4d22ce18b3ec2628804d0fa02b4af55cded41402/research/shannon-brier240-global-eighteen-guard-optimum.md), these are prime-power-avoiding examples at the optimal **primary cover size for this period**. This does not assert primal-power avoidance for all eighteen-guard templates.

```js
function replayEighteen(R){const output=[],allClauses=new Set();
const small=[3,5,7,11,13,17,31,41,61,97,151,241,257,331,673,1321], chosen=[3,7,31,151,1321];
const norm=(x,p)=>(x%p+p)%p;
function pow2(n,p){let x=1n,u=2n,k=BigInt(n),q=BigInt(p);for(;k;k>>=1n,u=u*u%q)if(k&1n)x=x*u%q;return Number(x);}
const clauses=new Set(),count=[0,0];
for(const [i,T] of R.entries()){
 const rows=T,ps=rows.map(x=>x[0]);
 if(rows.some(([p,d])=>240%d!==0||pow2(d,p)!==1))throw Error("period");
 const c=rows.map(([p,d,a,b])=>norm((a===null?-1:1)*pow2((d-(a??b))%d,p),p)), V=rows.map(([p,d])=>Array.from({length:240},(_,n)=>pow2(n%d,p)));
 const orbit=new Map();for(const q of ps)for(const p of small)if(q!==p){
  const a=q%p,X=new Set([1]);for(let t=a;t!==1;t=t*a%p)X.add(t);orbit.set(q+":"+p,X);
 }
 for(const mul of [0,1])for(const s of [-1,1])for(let n=0;n<240;n++){
  const val=ps.map((p,i)=>mul?Number((BigInt(c[i])*BigInt(V[i][n])+BigInt(s)+BigInt(p))%BigInt(p)):norm(c[i]+s*V[i][n],p));
  const f=ps.filter((_,i)=>!val[i]);if(!f.length)throw Error("cover");
  if(f.length!==1)continue;const q=f[0];
  for(const e of (mul?[1]:[-1,1])){
   const m=small.reduce((a,p,i)=>q!==p&&!orbit.get(q+":"+p).has(norm(e*val[ps.indexOf(p)],p))?a|1<<i:a,0);
   if(!m)output.push([i,mul,s,n,e,q]);allClauses.add(m);if(!mul)clauses.add(m);count[mul]++;
  }
 }
}

const L=[...allClauses].filter(m=>![...allClauses].some(q=>q!==m&&(q&m)===q));
const pc=x=>{let n=0;for(;x;x&=x-1)n++;return n;};let opts=[],k=Infinity;
if(!output.length)for(let s=1;s<1<<small.length;s++)if(pc(s)<=k&&L.every(m=>m&s)){if(pc(s)<k){opts=[];k=pc(s);}opts.push(small.filter((_,i)=>s>>i&1));}
return {counts:count,nonlocal:output.length,examples:output.slice(0,7),L:L.map(x=>small.filter((_,i)=>x>>i&1)),k,opts};
}
const rows18=[[[3,2,0,1],[7,3,null,1],[5,4,1,3],[31,5,null,2],[17,8,3,7],[11,10,5,0],[13,12,8,2],[151,15,null,9],[41,20,18,8],[241,24,7,19],[331,30,21,6],[61,60,26,56],[1321,60,14,44],[4562284561,120,78,18],[61681,40,18,38],[257,16,7,15],[97,48,15,39],[673,48,47,23]],[[3,2,0,1],[7,3,null,1],[5,4,1,3],[31,5,null,2],[17,8,3,7],[11,10,5,0],[13,12,8,2],[151,15,null,9],[41,20,18,8],[241,24,7,19],[331,30,21,6],[61,60,26,56],[1321,60,14,44],[4562284561,120,78,18],[61681,40,18,38],[257,16,7,15],[97,48,47,23],[673,48,15,39]],[[3,2,0,1],[7,3,null,1],[5,4,1,3],[31,5,null,2],[17,8,3,7],[11,10,5,0],[13,12,8,2],[151,15,null,9],[41,20,18,8],[241,24,7,19],[331,30,21,6],[61,60,26,56],[1321,60,14,44],[4562284561,120,78,18],[61681,40,18,38],[257,16,15,7],[97,48,23,47],[673,48,39,15]],[[3,2,0,1],[7,3,null,1],[5,4,1,3],[31,5,null,2],[17,8,3,7],[11,10,5,0],[13,12,8,2],[151,15,null,9],[41,20,18,8],[241,24,7,19],[331,30,21,6],[61,60,26,56],[1321,60,14,44],[4562284561,120,78,18],[61681,40,18,38],[257,16,15,7],[97,48,39,15],[673,48,23,47]]];
const z=replayEighteen(rows18);
if(z.nonlocal||z.counts.join()!=="2240,1120"||z.L.length!==8||z.k!==5||z.opts.map(x=>x.join()).join()!=="3,7,31,151,1321")throw Error(JSON.stringify(z));
```
