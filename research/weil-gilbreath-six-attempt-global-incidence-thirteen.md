# Six fresh pooled reads need 13 incidences globally

On the original twelve-toggle Pascal diagnostic, a six-attempt strategy with one silent lie, and no rereads needs at least **13 raw-coordinate incidences on some branch**. The optimum is unchanged if fan-in is capped at three. This allows arbitrary selection from all twelve raw sites, unrestricted gaps and cross-window pools. The [Erdős tree](https://github.com/eliottcassidy2000/math/blob/d7f61c0a8485ff2e7466aa7c979b1ecbd0d228c1/research/erdos-gilbreath-six-adaptive-raw-triples-original-pascal.md) already attains 13 on six sites. The additional result is a global lower bound; it does not search all decision trees, since the last possible first-mismatch branch reduces the search to four cases before testing earlier mismatches. This globalizes [Euler's six-site lower bound](https://github.com/eliottcassidy2000/math/blob/6b765e9980770554383da681411188ba3219c9b8/research/euler-pascal-six-attempt-fanin-three-incidence-thirteen.md).

## Necessary late branch

On the honest path the first five forms have distance at least two to every bad word, since the actual word can still match either last answer. Their four marked columns encode the even-weight code. Restrict the five rows to the marked toggles: the 168 possibilities are unordered, nonzero, distinct (the only dependence is their total). For any ordinary outsider let its even column be C(c); then c is zero or a singleton, since otherwise some bad word hides completely by deleting c and turning on that outsider. An odd outsider forces the systematic marked bank with odd column at its parity check, by the one-outsider argument of [Littlewood's classification](https://github.com/eliottcassidy2000/math/blob/f3177e1d1530683f177165d55ebf1476da28d342/research/littlewood-gilbreath-delayed-pooled-feedback-locality.md). This analysis only uses the distance on the honest prefix.

A first wrong answer on the fifth query leaves four independent pure-deletion rivals at the codewords e_i+e_j, with i the fifth queried row and j different. Their responses force the sixth form to be equal to row i on the marked coordinates. To be fresh it must toggle its coefficients on a nonempty set of outsiders. An ordinary outsider of type C(c) is forbidden in that set if one of the four marked messages y for these rivals satisfies wt(y+c)>=2: delete y+c and turn on just the one outsider. This is an admissible bad word with the same truthful response y. Thus it must also be rejected, forcing the repair coefficient on that outsider to agree with the opening row. We conservatively allow every odd outsider in the difference set; any further restriction can only eliminate candidates.

## Replay

Enumerate assignments of permitted columns to the eight outsiders. The orientation is explicit: P below acts on **query masks**, so a toggle functional goes to its raw mask by summing submasks. For each assignment evaluate the popcount of the irrevocably determined high raw bits before assigning the next lower toggle coordinate. The five opening masks can cost at most 11 because a possible fifth mismatch requires another nonempty query. Exactly 66 opening candidates pass that charge test with the three-site cap. None gives a legal last repair within total cost 12. If the fan-in cap is removed, 90 opening candidates and four opening/terminal/repair triples survive this necessary test; a second bounded search below eliminates all four, including all orders of the preceding four reads.

```js
function enumerate(cap) {
const wt=x=>x?1+wt(x&(x-1)):0,S=[1,2,3,11],O=[10,9,8,7,6,5,4,0],A=2062;
const P=Array.from({length:4096},(_,x)=>{let y=0;for(let j=0;j<12;j++)if(x>>j&1)for(let i=j;;i=(i-1)&j){y^=1<<i;if(!i)break;}return y;});
const W=P.map(wt);let banks=0,end=0,opts=[],sets=0,nodes=0;
function setup(R){
 let Q=R.map(r=>S.reduce((p,s,i)=>p|((r>>i&1)<<s),0));
 const C=Array.from({length:16},(_,x)=>R.reduce((p,r,i)=>p|((wt(r&x)&1)<<i),0));
 if(C.slice(1).some(c=>wt(c)<2))return;sets++;
 let Cs=[0,1,2,4,8], cs=Cs.map(x=>C[x]), types=Array(6).fill(0);
 let total=R.indexOf(15), sys=total>=0&&[1,2,4,8].every(r=>R.includes(r));
 if(sys)cs.push(1<<total);
 const st=R.map((_,i)=>Cs.findIndex(c=>C.every((v,y)=>!(v>>i&1)||wt(v)!==2||wt(y^c)<=1)));
 function go(j){
 nodes++;
 const mask=j===O.length?4095:4095^((1<<(O[j]+1))-1);
 let used=0;
 for(const q of Q){let n=wt(P[q]&mask);if(n>cap)return;used+=n}
 if(used>11)return;
 if(j===O.length){banks++;for(let i=0;i<5;i++){
  let free=(types[st[i]]||0)|types[5];
  for(let u=free;u;u=(u-1)&free)if(W[Q[i]^u]<=cap&&W[Q[i]^u]+used<=12){
   end++;opts.push([Q.map(x=>P[x]),i,P[Q[i]^u],used]);}
 }return;}
 const m=1<<O[j];
 for(let u=0;u<cs.length;u++){
  types[u]^=m;for(let i=0;i<5;i++)if(cs[u]>>i&1)Q[i]^=m;
  go(j+1);
  types[u]^=m;for(let i=0;i<5;i++)if(cs[u]>>i&1)Q[i]^=m;
 }
 }
 go(0);
}
function go(lo,R){if(R.length===5){setup(R);return;}for(let i=lo;i<=15-(4-R.length);i++)go(i+1,[...R,i]);}
go(1,[]);return {banks,end,opts,sets,nodes};
}
for(const [cap,b,e] of [[3,66,0],[12,90,4]]){
 const z=enumerate(cap);
 if(z.banks!==b||z.end!==e||z.sets!==168) throw Error(JSON.stringify(z));
}
```

Finite observation budget only, not an estimate for consecutive-prime gaps.

## Earlier discrepancies in the four unrestricted survivors

After the first mismatch the reference has no lie left. Its remaining path is forced: all answers must agree to accept, and another mismatch rejects. Thus for that branch it is enough to find an unordered set of fresh follow-up masks, within remaining attempt and incidence budgets. Each rival that has used no lie must be hit twice and each one-lie rival at least once. The recurrence keeps these two classes and checks each possible next pool, in increasing order to avoid re-enumerating a set. For each of the four unrestricted late triples, test all 24 orders of the other four opening masks and their earlier first-mismatch branches, starting at read four. In each case after checking disagreement at reads four, three, two, one, respectively **12, 6, 3, 0** orders remain. This rules out 12 even with unlimited fan-in.

```js
function earlier() {
const wt=x=>x?1+wt(x&(x-1)):0,P=x=>{let y=0;for(let i=0;i<12;i++)for(let j=i;;j=(j-1)&i){y^=(x>>j&1)<<i;if(!j)break;}return y};
const B=Array.from({length:4096},(_,i)=>i).filter(x=>wt(x)<4).map(x=>P(x^2062)), full=(1n<<299n)-1n;
const dict=Array.from({length:4095},(_,i)=>i+1).sort((x,y)=>wt(x)-wt(y)||x-y), Q=Array(4096), W=Array.from({length:4096},(_,i)=>wt(i));
for(const q of dict)Q[q]=B.reduce((s,x,i)=>s|((wt(q&x)&1)?1n<<BigInt(i):0n),0n);
let calls=0;
function cover(Z,O,k,b,lo,used){
 calls++;if(!(Z|O))return [];if(!k||!b||Z&&(k<2||b<2))return null;
 for(let at=lo;at<dict.length;at++){
  const q=dict[at];if(W[q]>b)break;if(used.includes(q))continue;
  if(k===1&&((Q[q]&O)!==O||Z))continue;
  if(k===2&&(Q[q]&Z)!==Z)continue;
  const z=Z&~Q[q],o=(O&~Q[q])|(Z&Q[q]);
  if(z===Z&&o===O)continue;
  const r=cover(z,o,k-1,b-W[q],at+1,used);if(r!==null)return [q,...r];
 }
 return null;
}
function state(prefix,flip){let Z=full,O=0n;for(let i=0;i<prefix.length;i++){let q=i===flip?Q[prefix[i]]:full^Q[prefix[i]];O=(O&q)|(Z&(full^q));Z&=q;}return [Z,O]}
const opts=[[[2,5,15,2056,2048],0,3,10],[[3,4,15,2056,2048],1,5,10],[[3,5,15,2056,2048],0,2,11],[[3,5,15,2056,2048],1,4,11]];
const results=[];
for(const [bank,last] of opts){
 const rest=bank.filter((_,i)=>i!==last), tail=bank[last];
 let counts=[0,0,0,0,0,0],example=[];
 function go(R){
  if(R.length===4){counts[0]++;const tree=[];
   for(let i=3;i>=0;i--){
    const p=R.slice(0,i+1),[Z,O]=state(p,i), budget=12-p.reduce((s,q)=>s+W[q],0);
    const rr=cover(Z,O,5-i,budget,0,p);if(rr===null)return;
    tree[i]=rr;counts[4-i]++;
   }
   example=[R,tail,tree];counts[5]++;return;
  }
  for(let q of rest)if(!R.includes(q))go([...R,q]);
 }
 go([]);results.push([bank,last,counts,example]);}
return {results,calls};
}
const z=earlier();
if(z.results.some(([, ,c])=>c.join(",")!=="24,12,6,3,0,0")) throw Error(JSON.stringify(z));
```
