# Gap-12 prime cones enter the binary alphabet at depth 68

**Theorem.** For consecutive primes with ordinary gaps at most 12, every normalized half-gap apex at depth 68 or later lies in \(\{0,1\}\). The cutoff is sharp for residue admissibility: a 68-gap word has depth-67 apex 2 and misses at least one class modulo every prime. This does not assert that the witness occurs in actual consecutive primes.

This sharpens [Cauchy's depth-99 proof](https://github.com/eliottcassidy2000/math/commit/4a29b80addcad26c82400c5f7b8f816874d9fe69), which supplies the complete bank of height-three anchors and the first wing bounds through prime 13. The new certificate lifts those anchors through prime 19 and then tests both full residue admissibility and the last Pascal bit.

## Proof

Set \(Dg_i=|g_{i+1}-g_i|\), with \(g_i\) the half-gaps at depth zero. By the [ternary depth-51 theorem](https://github.com/eliottcassidy2000/math/commit/3a8dcdf7f6313ce25439f99917237092e237a5a0), the only possible nonbinary apex at depth 68 is 2. Consider the last ancestor row \(j\ge3\) containing something above 2. If no such row exists, row 3 must be entirely \(\{0,2\}\) by backwards maximum rigidity, and Cauchy's row-3 graph has at most 43 extension transitions. If \(j\) exists, its child row is \(\{0,2\}\)-valued throughout, so row \(j\) has a common parity. The even case \(\{0,2,4\}\) forbids adjacent 0 and 4 in either order and is already bounded above by depth 53. In the odd case row \(j\) consists of 1s and 3s and has a first 3.

Fix the raw cone of that first 3; it has \(j+1\) gaps. Lift its start from the wheel through 11 to the wheel through 19. Independently grow a left wing, where every new row-\(j\) window has apex 1, and a right wing, where each has apex 1 or 3. The traversal on each wheel component is acyclic: no permitted step can cross the missing interval between the odd wheel points 113 and 127, or their even-period translates. A new length-\((j+1)\) window cannot use both a left-added and a right-added gap. The product of the two wing lists is therefore exact on each fixed lift. The memoized longest extensions discard infeasible splits of the target length without discarding any valid raw words.

Test the remaining words against every further prime up to the number of marked sites. Passing these tests is not yet enough for apex 2. If \(b_i\) indicates a 3 in row \(j\), the terminal apex equals \(2(D^{68-j}b)_0\): the common translation by 1 disappears after one step, and binary difference then is XOR. Equivalently, it is twice the Pascal submask read of the height-three bit strip. The replay directly evaluates the unsigned triangle for every admissible survivor.

The anchor bank assumes a prime start above 47 because it checks small prime divisors through 47. A block with at least 68 gaps starting at or below 47 must pass 113,127, since there are fewer than 68 primes up to 127. That block cannot have cap 12. Finally the binary alphabet is closed under absolute difference, so the depth-68 result propagates.

## Census and lower witness

At depth 68, only four first-mark levels survive the through-19 wing bound. Counts are per first-mark level:

| First height-three row | Wheel words | Fully admissible words | Apex 2 |
|---:|---:|---:|---:|
| 16 | 384 | 0 | 0 |
| 19 | 5280 | 4 | 0 |
| 20 | 4224 | 960 | 0 |
| 22 | 192 | 0 | 0 |

Thus 10,080 wheel words become 964 fully admissible words, and the exact terminal read eliminates every one as a height-two candidate. At depth 67, row 19 permits 1,556 admissible words but none with apex 2; row 20 permits 1,008, all with apex 2. This distinguishes a genuine terminal parity obstruction from a shortage of admissible wheel paths.

The normalized depth-67 witness is

    34635154663236364656121656433534326153346234365664545456162151563421

Its ordinary span is 536. All 69 marked sites are admissible, and its literal apex is 2. Under the prime \(k\)-tuples conjecture this could occur as a consecutive prime block: use a different auxiliary prime larger than the span for each omitted intermediate site, force that site composite by CRT without hitting a marked site, and apply the conjecture on the resulting progression.

## Replay

Take the JavaScript block in [Cauchy's immutable anchor proof](https://github.com/eliottcassidy2000/math/blob/4a29b80addcad26c82400c5f7b8f816874d9fe69/05-knowledge/results/cauchy_gilbreath_cap_six_binary_cutoff_20261212.md) through, but not including, the line starting “const A=anchors(),C=three(A);”. The unchanged original block verifies the input bank and earlier wing bounds. Append the following code instead of its original driver. Every first-mark level whose previous bound reaches 67 (checking both the cutoff and its predecessor) is checked.

```js
const N=W*13*17*19,VV=new Uint8Array(N).fill(1);
for(const p of [3,5,7,11,13,17,19])for(let x=0;x<N;x+=p)VV[x]=0;
function lift(x,s){
 let y=[x],m=W;
 for(const p of [13,17,19]){
  let z=[],bad=0;for(const h of s)bad|=1<<((p-h%p)%p);
  for(const u of y)for(let i=0;i<p;i++){const v=u+i*m;if(!(bad>>>(v%p)&1))z.push(v);}
  y=z;m*=p;
 }
 return y;
}
function admissible(g){
 const x=[0];for(const h of g)x.push(x.at(-1)+2*h);
 const ps=[];for(let p=2;p<=x.length;p++)if(ps.every(q=>p%q))ps.push(p);
 return ps.every(p=>new Set(x.map(y=>y%p)).size<p);
}
function census(j,B,lo,hi){
 let max=-1;const rows=Array.from({length:hi+1},()=>({raw:0,legal:0,high:0,seen:new Set(),witness:null}));const maps=[new Map(),new Map()];
 function* step(x,c,d){
  for(let h=1;h<=6;h++){
   const y=(x+2*d*h+N)%N;if(!VV[y])continue;
   const u=[...c,h],z=rd(u);
   if(z===1||(d===1&&z===3))yield [y,u.slice(1),h];
  }
 }
 function end(x,c,d){
  const M=maps[(d+1)/2],key=x+":"+c.join("");if(M.has(key))return M.get(key);
  let m=0;for(const [y,v] of step(x,c,d))m=Math.max(m,1+end(y,v,d));M.set(key,m);return m;
 }
 function go(x,c,d,k,w,f){
  if(!k){f(w);return;}for(const [y,v,h] of step(x,c,d))if(end(y,v,d)>=k-1){w.push(h);go(y,v,d,k-1,w,f);w.pop();}
 }
 for(const {x,w} of B){
  const s=[0];for(const h of w)s.push(s.at(-1)+2*h);
  const L=w.slice(0,j).reverse(),R=w.slice(-j);
  for(const y of lift(x,s)){
   const q=(y+s.at(-1))%N,l=end(y,L,-1),r=end(q,R,1);
   max=Math.max(max,j+l+r);
   for(let T=lo;T<=Math.min(hi,j+l+r);T++){const row=rows[T];
   for(let k=Math.max(0,T-j-r);k<=Math.min(l,T-j);k++)
    go(y,L,-1,k,[],pre=>go(q,R,1,T-j-k,[],post=>{
     row.raw++;const g=pre.slice().reverse().concat(w,post),key=g.join("");
     if(row.seen.has(key))return;row.seen.add(key);
     if(!admissible(g))return;row.legal++;if(val(g)===2){row.high++;row.witness??=key;}
    }));
   }
  }
 }
 return [j,max,rows.map((r,T)=>[T,r.raw,r.seen.size,r.legal,r.high,r.witness]).filter(r=>r[1])];
}
const A=anchors(),C=three(A);
if(C.reduce((s,r)=>s+r.length,0)!==212668)throw Error("anchor count");
const results=[];
for(const [j,d] of expected[0].map((d,i)=>[i+3,d]).filter(([j,d])=>d>=67)){
 const row=census(j,C[j],67,d);results.push(row);console.log(JSON.stringify(row));
}
const expected67=[[16,512,512,0,0],[19,13088,13088,1556,0],[20,4512,4512,1008,1008],[22,576,576,0,0]],expected68=[[16,384,384,0,0],[19,5280,5280,4,0],[20,4224,4224,960,0],[22,192,192,0,0]];
const at=T=>results.flatMap(([j,m,rows])=>rows.filter(r=>r[0]===T).map(r=>[j,...r.slice(1,5)]));
if(JSON.stringify(at(67))!==JSON.stringify(expected67)||JSON.stringify(at(68))!==JSON.stringify(expected68))throw Error("census");
if(results.some(([j,m,rows])=>rows.some(r=>r[0]>=68&&r[4]!==0)))throw Error("nonbinary apex");
const witness="34635154663236364656121656433534326153346234365664545456162151563421";
if(witness.length!==68||val([...witness].map(Number))!==2||!admissible([...witness].map(Number)))throw Error("witness");
console.log("done");
```
