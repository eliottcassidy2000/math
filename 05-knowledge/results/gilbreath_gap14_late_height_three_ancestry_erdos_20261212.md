# Gap-14 Gilbreath: last height-three ancestors at rows 80–82

**Proved by exact finite replay.** In a consecutive odd-prime window with ordinary gaps at most 14, any half-gap apex 2 at depth **93 or later** has its entire raw ancestor strip at row 80 in \(\{0,2\}\). For actual starts at or below \(10^{22}\), this is already true at every depth **83 or later**. This prunes the ancestry of a prospective late 2, not a new global binary cutoff. [Nemenyi's concurrent binary bound](https://github.com/eliottcassidy2000/math/commit/20edafeea6ecc84501cebaad2ae5c4f9bcbeb7ce) already rules out every 2 at depth 217.

## Why the branches are complete

Let \(Dg_i=|g_{i+1}-g_i|\), with \(g\) the half-gaps, and consider a target cone of depth \(T\ge83\). Row 83 is ternary by [the sharp ternary cutoff](https://github.com/eliottcassidy2000/math/commit/bffc418a6286735fae73fb61c67bb051b70d2a9f). If the apex is 2, maximum rigidity makes the whole row-83 strip even: going backward, a strip of even differences forces all parents to have the same parity, and a difference 2 under cap 2 requires 0 and 2. This observation iterates starting from the apex.

Rows 80 through 82 are capped by 3 by [the height-three cutoff and independently replayed witness construction](https://github.com/eliottcassidy2000/math/commit/e511a7d86766b931a88878cf18e22994cffb5e00). Descending from row 83, the same parity rule now gives either \(\{0,2\}\) or \(\{1,3\}\) on each complete ancestor strip. Stop at the first odd strip if any. It must contain a 3 to yield a later 2. For its row \(j\in\{80,81,82\}\), choose the *leftmost* 3 as an anchor of \(j+1\) raw gaps. Each ancestor anchor at these depths has its earlier height-four anchor at row 20: the cited depth-80 census after five masks forces this, and the certificate propagates to a longer candidate by restricting the shifted strip to 81 raw gaps about its distinguished height-four anchor. The flat branch without a height-four anchor has last height 3 by depth 58. Thus the sharp ternary replay, restricted to its row-20 branch and collecting height-three outputs, gives the complete anchor banks of size 240, 192 and 72.

Extend each anchor left only when the new row-\(j\) entry is 1, and right when it is 1 or 3. A window producing a new entry cannot span both wings, since the anchor itself already has \(j+1\) raw gaps. Append arithmetic offsets in one shared coordinate frame. For each odd prime through 101 maintain the set of occupied residues. A filled set can never be undone, so prune immediately. All reached lengths have fewer than 102 sites, hence a larger modulus cannot be filled. For actual prime windows whose start exceeds 101, the non-filling constraint is necessary. Direct checks of the shorter anchor windows cover every prime start through 101.

Finally on an odd strip \(1+2b\), with \(b\) binary, the first unsigned difference is \(2Db\) and the later read is \(2D^{T-j}b\). The latter binary value is the parity of \(b_t\) over the submasks \(t\) of \(T-j\). The code also checks the literal absolute-difference apex of every survivor at depths at least 83.

| Last odd ancestor row | Anchor words | Last admissible extension depth | Last depth reaching 2, for \(T\ge83\) |
|---:|---:|---:|---:|
| 80 | 240 | 84 | 84 |
| 81 | 192 | 93 | 92 |
| 82 | 72 | 83 | none |

At the last depth 93 for row 81, four admissible words remain but all four have even Pascal read. At depth 92 there are sixteen admissible witnesses, for example:

    513546245312343216365612345672456132726343327212765456765612165676542367323423613654321276516

It has a literal height-two apex and the whole row-81 strip is odd. It is not claimed to occur in primes. Thus 93 is sharp only for this particular ancestry question in the admissibility model.

For the finite actual check collect all 402 distinct words with \(T\ge83\) passing one of these three branches and reaching 2. Combine the missing start residues through 53. This gives 33,024 word/residue pairs, with least positive representative 2,414,844,279,617,117. There are 10,133,762 positive representatives through \(10^{22}\), counted with their words. Divisibility tests from 59 through 3000 reject every one. All representatives exceed the sieve primes, so none of the rejections are caused by equality to a marked prime.

## A constraint for the complementary branch

For survivors at depths at least 93, row 80 is already even. If \(x_i=(p_i-1)/2\), with shift \(S\), then \((1+S)^{81}x=0\) mod 2, on every fitting window. In particular
\[
(x_i+x_{i+1})+(x_{i+16}+x_{i+17})+(x_{i+64}+x_{i+65})+(x_{i+80}+x_{i+81})=0\pmod2.
\]
So the remaining search can impose a four-position test on half-gap parity before the coarser equality of point parities 128 places apart. This note does not yet rerun the binary cutoff with those extra tests.

## Three archive draws

- [March tournament alphabets](https://github.com/eliottcassidy2000/math/commit/445ed1ecc26be02acd64a7c3e5e53a1d009704e7) separates an evaluation parity from the integer observable. The matching loss test here is that row 81 still has four admissible extensions at depth 93, but none retains an apex 2.
- [June radius-one runner bands](https://github.com/eliottcassidy2000/math/commit/05ee40b924659b9d5a83e89ff7c08c28a4ef04d2) tracks individual residue deficits rather than a pooled deficit. Here a two-wing join is killed by filling even a single prime mask, and the finite-value sieve uses the whole missing-residue vector.
- [October Pascal tower](https://github.com/eliottcassidy2000/math/commit/c360c0dfcb77f670900a4b2e119cdac2d885c3e0) keeps exact shallow/deep binomial transfer. Here its binary counterpart is the sparse tap read at each final depth, checked against the literal integer triangle.

## Replay

Pass [the upstream ternary Markdown result](https://github.com/eliottcassidy2000/math/blob/bffc418a6286735fae73fb61c67bb051b70d2a9f/05-knowledge/results/nemenyi_gilbreath_gap14_sharp_ternary_depth83_20261212.md) as the first argument to this Node script. The only change to its generator is collecting the actual high words for rows 80–82 in the already-certified row-20 branch.
```js
const raw=require('node:fs').readFileSync(process.argv[2],'utf8');
const upstream=raw.split("\x60\x60\x60js")[1].split("\x60\x60\x60")[0]
 .split("const A=bank();")[0]
 .replaceAll("r.high++;r.ex??=s;","r.high++;H[d].add(s);r.ex??=s;")
 .replaceAll("console.log(JSON.stringify(r));","");
const bank=Function("const H=Array.from({length:83},()=>new Set());"+upstream+
 "const A=bank(); exactShift(A,80,82,20,20); return H.map(x=>[...x]);")();
function wings(j,bank){
const prime=n=>n>=2&&Array.from({length:Math.floor(Math.sqrt(n))-1},(_,i)=>i+2).every(d=>n%d);
const Q=Array.from({length:100},(_,i)=>i+3).filter(prime),F=Q.map(q=>(1n<<BigInt(q))-1n);
const res=(x,q)=>(x%q+q)%q;
const edge=w=>{let e=[];for(const g of w)e=up(e,g);return e;};
function up(e,g){const n=[g];for(let i=0;i<Math.min(e.length,j);i++)n.push(Math.abs(n[i]-e[i]));return n;}
const counts=new Map();const words=[];let visits=0;
for(const word of bank){
 const w=[...word].map(Number),ends=[0];for(const g of w)ends.push(ends.at(-1)+g);
 const mask=Q.map(q=>ends.reduce((a,x)=>a|(1n<<BigInt(x%q)),0n));
 if(mask.some((m,i)=>m===F[i])||edge(w)[j]!==3)throw Error("anchor");
 function add(m,z){const n=[];for(let i=0;i<Q.length;i++){const v=m[i]|(1n<<BigInt(res(z,Q[i])));if(v===F[i])return null;n.push(v);}return n;}
 function right(m,e,z,L,b,R){
  if(++visits>2e6)throw Error("overflow");
  const d=j+b.length-1;if(d>=101)throw Error("raise ceiling");
  let bit=0,k=b.length-1;for(let t=k;;t=(t-1)&k){bit^=b[t];if(!t)break;}
  const a=counts.get(d)??[0,0];a[0]++;a[1]+=bit;counts.set(d,a);
  if(bit&&d>=83)words.push(L.slice().reverse().join('')+word+R.join(''));
  for(let g=1;g<=7;g++){const f=up(e,g),v=f[j];if(v!==1&&v!==3)continue;
   const h=add(m,z+g);if(h){b.push(+(v===3));R.push(g);right(h,f,z+g,L,b,R);R.pop();b.pop();}
  }
 }
 function left(m,e,z,L){
  right(m,edge(w),ends.at(-1),L,[...Array(L.length).fill(0),1],[]);
  for(let g=1;g<=7;g++){const f=up(e,g);if(f[j]!==1)continue;
   const h=add(m,z-g);if(h){L.push(g);left(h,f,z-g,L);L.pop();}
  }
 }
 left(mask,edge(w.slice().reverse()),0,[]);
}
return {words,visits,counts:[...counts].sort((a,b)=>a[0]-b[0])};}
function offsets(words){
const prime=n=>n>=2&&Array.from({length:Math.floor(Math.sqrt(n))-1},(_,i)=>i+2).every(d=>n%d);
const all=Array.from({length:3001},(_,n)=>n).filter(prime),Q=all.filter(q=>q<=53);
const lim=10n**22n; let trials=0,pass=[],bez=0,min=null;
for(const w of words){
 let h=0;const off=[0];for(const g of w){h+=2*Number(g);off.push(h);}
 let c=[0n],M=1n;
 for(const q of Q){
  const p=BigInt(q),fq=off.reduce((b,x)=>{b[x%q]=true;return b;},Array(q).fill(false));
  const U=[];
  for(const r of c){let s=Number(r%p),m=Number(M%p);for(let k=0;k<q;k++){if(!fq[(q-s)%q])U.push(r+BigInt(k)*M);s=(s+m)%q;}}
  c=U;M*=p;
 }
 bez+=c.length;
 const z=all.filter(x=>x>53).map(q=>[BigInt(q),off.reduce((b,x)=>{b[x%q]=true;return b;},Array(q).fill(false))]);
 for(const r of c){if(min===null||r<min)min=r;if(r<=3000n)throw Error("small residue");for(let s=r;s<=lim;s+=M){trials++;if(z.every(([q,b])=>!b[Number((q-s%q)%q)]))pass.push(s.toString());}}
}
return [bez,min?.toString(),trials,pass];
}
function apex(w){w=[...w].map(Number);for(let i=w.length-1;i;i--)for(let j=0;j<i;j++)
 w[j]=Math.abs(w[j]-w[j+1]);return w[0];}
const J=[80,81,82], scans=J.map(j=>wings(j,bank[j]));
const w=[...new Set(scans.flatMap(z=>z.words))];
const limits=scans.map(s=>Math.max(0,...s.words.map(x=>x.length-1)));
if(J.map(j=>bank[j].length).join()!=='240,192,72'||
   scans.map(z=>z.visits).join()!=='822,568,102'||
   limits.join()!=='84,92,0'||w.length!==402||w.some(x=>apex(x)!==2))throw Error("branch");
const checked=offsets(w);
if(JSON.stringify(checked)!==JSON.stringify([33024,"2414844279617117",10133762,[]]))throw Error("CRT");
const ps=[];for(let p=2;p<=2000;p++)if(ps.every(q=>p%q))ps.push(p);
for(let j of J)for(let i=1;ps[i]<=101;i++){
 const g=ps.slice(i+1,i+j+2).map((p,k)=>(p-ps[i+k])/2);
 if(g.length!==j+1||Math.max(...g)<=7&&apex(g)>2)throw Error("small prime");
}
for(let i=0;i<J.length;i++)console.log(J[i],scans[i].counts);
console.log(checked);
```
