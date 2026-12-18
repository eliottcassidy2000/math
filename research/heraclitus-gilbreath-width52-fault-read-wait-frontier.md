# Width 52: the exact one-fault read versus waiting frontier

Use the full-guard width-52 setting of the [read-versus-wait theorem](https://github.com/eliottcassidy2000/abstract-structures/blob/7c8a738f00a072913f6d911b6e74c43e65317e52/abstract-concepts/gilbreath-future-apex-parity-read-time-frontier.md): both mandatory exact integer products, the first and last three parity bits, and the old apex parity are known exactly. Only named future apex parity reports can be faulty. Append parities are common to all candidates, and no phase is read twice. As in the source, there are 93 surviving signed trades up to sign reversal, and every future comparison repeats after 64 appends.

**One flagged erasure.** No bank works by append 18. The exact minimum is seven reads at deadlines 19–21, six at deadlines 22–57, and five from 58 onward. Witnesses at the first time in each band:
```
deadline 19: 1,3,4,6,17,18,19
deadline 22: 1,4,8,17,19,22
deadline 58: 1,4,34,51,58
```

**One wrong bit.** The exact minimum is nine reads at every deadline from 26 onward. Nothing works earlier. An earliest witness is
```
1,2,3,4,8,19,21,24,26.
```
Thus in the one-lie model waiting a full period buys no reduction in the read count; an erasure still has a substantial wait tradeoff.

## Exact completeness

For each realizable trade mark all phases where the two candidate apices disagree, using the source's Lucas formula. Each pair requires distance at least two for one erasure and three for one lie, so a fixed bank is exactly a multicover. For a trade with fewer than d occurrences in the prefix, no algorithm that reads that prefix nonadaptively can attain distance d. The last required first, second and third occurrences in the full trade list are at 18, 19 and 26 respectively. In particular the earliest fault deadlines come directly from individual trades.

For the remaining lower bounds, a feasible completion must cover every residual demand. If one row has exactly as many available phases as it still needs, all are mandatory. Otherwise choose a row and branch on the first available phase of that row selected by the completion, excluding all earlier choices in that row's branch order. This is exhaustive; if residual demand is b, the last b−1 positions cannot be the first. The failed tests for distance two are six reads by 21 (13 nodes), five by 57 (4,407 nodes), and four by 64 (627 nodes). For distance three, eight by 64 fails after 573,229 nodes. Search cap exhaustion is an error, not an exclusion.

## Replaying the new bounds

Run the source replay through its construction of Z (the 93 sets of trade support sites), retaining pp. Then append:
```js
const P=Z.map(D=>Array.from({length:64},(_,i)=>pp(D,52+i))
  .reduce((m,b,i)=>m|(BigInt(b)<<BigInt(i)),0n));
const pc=x=>{let a=0;while(x){x&=x-1n;a++;}return a;};
function solve(P,H,k,d,cap=3e6){let N=0,L=(1n<<BigInt(H))-1n;
 function dfs(sel,avail,left){
  if(++N>cap)throw Error("cap");let B=null, best=Infinity, demand=0,live=[];
  for(const p of P){let m=d-pc(p&sel);if(m<=0)continue;if(m>left)return null;let h=p&avail,n=pc(h);if(n<m)return null;if(n===m)return dfs(sel|h,avail^h,left-n);let f=n/m;if(f<best){B=h;best=f;demand=m;}live.push(h);}
  if(B===null)return sel;
  let used=0n, opts=[];for(let x=B;x;){let v=x&-x;x^=v;opts.push([v,live.reduce((n,z)=>n+Number(!!(z&v)),0)]);}
  opts.sort((a,b)=>b[1]-a[1]);
  for(let i=0;i<=opts.length-demand;i++){let v=opts[i][0];used|=v;let s=dfs(sel|v,avail&~used,left-1);if(s!==null)return s;}
  return null;
 }
 let s;try{s=dfs(0n,L,k)}catch(e){return {cap:true,N};}return {N,out:s!==null?Array.from({length:H},(_,i)=>i+1).filter(i=>s&(1n<<BigInt(i-1))):null};
}
const witness=(a,d)=>{
 const b=a.reduce((z,i)=>z|(1n<<BigInt(i-1)),0n);
 if(P.some(p=>pc(p&b)<d))throw Error("invalid bank");
};
witness([1,3,4,6,17,18,19],2);witness([1,4,8,17,19,22],2);
witness([1,4,34,51,58],2);witness([1,2,3,4,8,19,21,24,26],3);
for(const [h,k,d,n] of [[21,6,2,13],[57,5,2,4407],[64,4,2,627],[64,8,3,573229]]){
 const r=solve(P,h,k,d);if(r.cap||r.out||r.N!==n)throw Error("lower check");
}
for(const [d,h] of [[2,19],[3,26]]){
 const lo=(1n<<BigInt(h-1))-1n, hi=(1n<<BigInt(h))-1n;
 if(!P.some(p=>pc(p&lo)<d)||P.some(p=>pc(p&hi)<d))throw Error("wait");
}
```
This is fixed binary mask recovery, not an adaptive bound or an unsigned gap reconstruction, and does not assert prime realizability of the 93 trades.
