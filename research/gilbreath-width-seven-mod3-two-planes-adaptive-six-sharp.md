# Two upper planes with S mod 3: six reads are sharp even adaptively

In [Shannon's three-symbol model](./gilbreath-width-seven-optimal-span-alphabet-two-independent-errors.md), trust top parity and compressed span S mod 3. One direction sign and independently one fresh read may be wrong. Both upper bit planes of the width-seven capped cone are available without rereads. The exact worst-case minimum is **six**, even on actual consecutive primes. Allowing feedback does not improve the selected simultaneous bank on any of the 761 mixed-label wheel transcripts.

## Exact adaptive replay

At each transcript, group the physical bit sites by their truth mask across candidate words, identifying a mask and its complement by relabeling the answer. The state is two disjoint masks A,B of surviving words with respectively zero and one fresh lies already used, plus the remaining multiplicities of query types. On an answer compatible with mask V, the new state is
```
(A & V, (B & V) | (A & ~V)).
```
This accounts only for the fresh lie: every initial candidate has already passed the independent one-sign baseline. Terminal states have at most one label among survivors. Minimize over physical query types and maximize over the two answers. Induction on remaining physical sites proves exactness. A type can be capped at three sites: after three readings of the same type the truthful bit is fixed by majority for all surviving candidates, so further queries of that type can be replaced in any decision tree by following the truthful branch without a read. Constant types can likewise be skipped.

The exact wheel histogram is 754 reports needing 3, one needing 4, five needing 5, and one needing 6, identical to the simultaneous histogram. The hard report is parity 1001010, tag 0, noisy signs 200002201111011201102. Its four candidates have starts **5,045,057; 83; 20,725,451; 27,186,307** in the row order below. Only the third goes hot, at depth one. At full precision all four are genuine consecutive prime windows. Thus the identified hard report is not a wheel-only obstruction; the replay verifies that its physical masks (up to complement and cap) are 1:1, 2:3, 4:1, 6:1, 7:3 in this candidate order.

```js
function scan(C){
const cand=new Map();
function go(w,c,off){
 if(w.length===7){cand.set(w.join(),null);return}
 for(let i=1;i<=7;i++){if(c+(i>4)>2)continue;const o=[...off,off.at(-1)+2*i];if([3,5,7].some(p=>o.length>=p&&new Set(o.map(x=>x%p)).size===p))continue;go([...w,i],c+(i>4),o);}
}
go([],0,[0]);
const bank=new Map();let mx=0,ex=null;
for(const [str,p] of cand){const w=str.split(",").map(Number), S=w.reduce((a,x)=>a+(x>>1),0), t=S%3, key=w.map(x=>x&1).join("")+t+":";
let a=w,dir="",L=[],bits=[];while(a.length){L.push(a[0]);bits.push(...a.flatMap(x=>[x>>1&1,x>>2&1]));const d=a.slice(1).map((x,i)=>x-a[i]);dir+=d.map(x=>1+Math.sign(x)).join("");a=d.map(Math.abs);}
const hot=L.findIndex((x,i)=>i>0&&x>1);
const ds=[dir];for(let i=0;i<dir.length;i++)for(const c of "012")if(dir[i]!==c)ds.push(dir.slice(0,i)+c+dir.slice(i+1));
for(const d of ds){const k=key+d;if(!bank.has(k))bank.set(k,[]);let ar=bank.get(k);ar.push({w,p,hot,dir,bits});const z=new Set(ar.map(e=>e.hot)).size;if(z>mx){mx=z;ex=[k,ar];}}
}


let hist={},hard=[];
for(const [k,ar] of bank){
 if(new Set(ar.map(e=>e.hot)).size<2)continue;
 const l=ar.length,full=(1<<l)-1,M=new Map();
 for(let j=0;j<56;j++){let v=ar.reduce((s,a,i)=>s+(a.bits[j]<<i),0);v=Math.min(v,v^full);if(v)M.set(v,Math.min(3,(M.get(v)||0)+1));}
 const masks=[...M.keys()],c=[...M.values()],memo=new Map();
 function f(A,B){
   const union=A|B;let label=null,diff=false;for(let i=0;i<l;i++)if(union>>i&1){if(label===null)label=ar[i].hot;else if(label!==ar[i].hot){diff=true;break;}}
   if(!diff)return 0;const key=A+","+B+":"+c.join();if(memo.has(key))return memo.get(key);let ans=99;
   for(let i=0;i<c.length;i++)if(c[i]){const v=masks[i],not=v^full;--c[i];ans=Math.min(ans,1+Math.max(f(A&v,(B&v)|(A&not)),f(A&not,(B&not)|(A&v))));++c[i];}
   memo.set(key,ans);return ans;
 }
 const z=f(full,0);hist[z]=(hist[z]||0)+1;if(z>=5)hard.push([z,k,ar.map(e=>[e.w,e.hot])]);
}return [hist,hard];}
const [hist,hard]=scan(0);
if(JSON.stringify(hist)!=='{"3":754,"4":1,"5":5,"6":1}')throw hist;
const row=hard.find(x=>x[0]===6);
if(row[1]!=="10010100:200002201111011201102")throw row;
const starts={"3,4,2,1,2,1,2":83,"1,2,4,3,2,1,2":5045057,"3,6,4,3,2,1,2":20725451,"5,6,4,3,2,3,4":27186307};
const P=n=>{if(n<2)return false;for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true};
for(const [w] of row[2]){let p=starts[w.join()];if(!p||!P(p))throw p;for(const g of w){for(let j=1;j<2*g;j++)if(P(p+j))throw [p,j];p+=2*g;if(!P(p))throw p;}}
```

The [older erasure feedback audit](./gilbreath-cap14-adaptive-extra-read-tradeoff.md) saves reads when an erasure is declared, whereas this separate sign-plus-lie model does not. The [four-symbol second-plane tag](./gilbreath-width-seven-four-tag-wrong-sign-and-fresh-lie.md) pays one extra trusted symbol to cut the cost to three. The [pooled-one-lie model](./gilbreath-width-seven-pooled-lie-adaptive-no-cell-reread.md) has a different coupling between baseline and fresh answers, so its feedback advantage does not contradict this result. This is a theorem about S mod 3, not a claim about every possible three-symbol tag, and not a prime-2 wall proof.
