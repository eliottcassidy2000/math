# Feedback saves the thirteenth read on the actual five-bit prime fibres

The [fixed two-lie budget is thirteen](https://github.com/eliottcassidy2000/math/blob/d5a4856f3ee58cfdea2672b0b110d8f7ab9b9a1f/research/littlewood-gilbreath-depth27-mixed-fault-and-two-lie-banks.md). The exact adaptive budget is **twelve** on both full 32-state depth-27 prime fibres. The same strategy reads only cells in the first seven positions of the depth-27 lane and descendants within those seven cells down to depth 29. It starts at depth 27, position 0. It never rereads a cell. Neither adaptive correctness nor the source fibres depend on a probabilistic independence assumption.

Eleven reports are impossible even for arbitrary binary questions. Pad all branches to eleven; for a fixed truth there are 1+11+55 distinct transcripts with at most two false answers, since following the fixed truth along the decision tree recovers exactly the positions of the errors. The disjoint sets for 32 truths need 2144 transcripts, above 2048. The Fano obstruction from the fixed-bank proof is not imposed on adaptive leaves.

## Decision replay and exact shallow boundary

The state is three disjoint 32-bit masks A,B,C for candidates with zero, one and two inconsistencies, plus the unused cells. If the chosen response holds on mask P, update to `(A∩P, (B∩P)∪(A\P), (C∩P)∪(B\P))`. A state with q more queries must fit
```
|A|·(1+q+binom(q,2)) + |B|·(1+q) + |C| ≤ 2^q.
```
This is a safe pruning inequality. Constant queries cannot improve a worst-case budget, since the adversary can reply truthfully and leave the same candidate state. Equivalent physical cells with the same check are interchangeable at the current step, while fresh later copies are kept.

The decision search succeeds at depth 29 in 1407 nonterminal state checks. Restricting the same seven-cell window to depth 28 fails at twelve (11,504 checked states). This proves the sharp cutoff for the specified window, **not** for a larger lane with extra physical occurrences. The winning tree is separately traversed on every nonempty answer branch using the **literal integer rows** already verified for the [raw-shore fibre](https://github.com/eliottcassidy2000/math/blob/ec2b0680eb132b3ce19824fdb8a33fb082f19d00/research/littlewood-gilbreath-depth27-full-five-bit-consecutive-prime-fibre.md) and the [chord fibre](https://github.com/eliottcassidy2000/math/blob/10edcf867b088f2ff56e52f3e718b6ddc7a33af7/research/littlewood-gilbreath-depth27-chord-realization-nine-read-repair.md). Both verifications terminate at single truthful candidates on 1728 leaves and use at most twelve reports. The recovered truth is parity, not the integer row itself.

```js
function adaptive(L,n){
let A=[1,2,4,8,16];for(let i=5;i<L;i++)A.push(A[i-5]^A[i-4]^A[i-1]);const Q=[];
for(let r=0;A.length&&r<=2;r++){A.forEach((v,i)=>{if(v)Q.push([r,i,v]);});A=A.slice(1).map((x,j)=>x^A[j]);}
const pc=n=>{n=n-((n>>>1)&0x55555555);n=(n&0x33333333)+((n>>>2)&0x33333333);return (((n+(n>>>4))&0x0f0f0f0f)*0x1010101)>>>24;};
const par=x=>pc(x)&1,QD=Q.map(([r,i,x])=>Array.from({length:32},(_,t)=>par(t&x)).reduce((m,b,j)=>m|(b<<j),0));
const O=n=>n*(n-1)/2+n+1;
const wt=(a,b,c,r)=>pc(a)*O(r)+pc(b)*(r+1)+pc(c);
const memo=new Map(),yes=new Map();let checked=0,over=false;
const full=(1<<Q.length)-1;
function solve(a,b,c,available,r){
 if(pc(a|b|c)<=1)return true;
 if(!r||wt(a,b,c,r)>2**r)return false;
 let k=[a,b,c,available,r].join();if(memo.has(k))return false;if(yes.has(k))return true;if(++checked>3000000){over=true;return false;}
 let seen=new Set(),cand=[];
 for(let j=0;j<Q.length;j++)if(available&(1<<j)){
  let p=QD[j];if(seen.has(p))continue;seen.add(p);
  if(!(p&(a|b|c))||!(~p&(a|b|c)))continue;
  let x=[a&p,(b&p)|(a&~p),(c&p)|(b&~p)],y=[a&~p,(b&~p)|(a&p),(c&~p)|(b&p)];
  let u=wt(...x,r-1),v=wt(...y,r-1);if(Math.max(u,v)>2**(r-1))continue;
  if(v>u)[x,y]=[y,x];cand.push([Math.max(u,v),j,x,y]);
 }
 for(let [u,j,x,y] of cand.sort((X,Y)=>X[0]-Y[0])){let B=available&~(1<<j);if(solve(...x,B,r-1)&&solve(...y,B,r-1)){yes.set(k,j);return true;}if(over)return false;}
 memo.set(k,0);return false;
}
const found=solve(-1,0,0,full,n);return [found,checked,over,yes.size,Q,found?[...yes]:[]];
}
const found=adaptive(7,12);
if(!found[0]||found[2]||found[1]!==1407)throw Error("decision search");
const shallow=(function adaptive(L,n){
let A=[1,2,4,8,16];for(let i=5;i<L;i++)A.push(A[i-5]^A[i-4]^A[i-1]);const Q=[];
for(let r=0;A.length&&r<=1;r++){A.forEach((v,i)=>{if(v)Q.push([r,i,v]);});A=A.slice(1).map((x,j)=>x^A[j]);}
const pc=n=>{n=n-((n>>>1)&0x55555555);n=(n&0x33333333)+((n>>>2)&0x33333333);return (((n+(n>>>4))&0x0f0f0f0f)*0x1010101)>>>24;};
const par=x=>pc(x)&1,QD=Q.map(([r,i,x])=>Array.from({length:32},(_,t)=>par(t&x)).reduce((m,b,j)=>m|(b<<j),0));
const O=n=>n*(n-1)/2+n+1;
const wt=(a,b,c,r)=>pc(a)*O(r)+pc(b)*(r+1)+pc(c);
const memo=new Map(),yes=new Map();let checked=0,over=false;
const full=(1<<Q.length)-1;
function solve(a,b,c,available,r){
 if(pc(a|b|c)<=1)return true;
 if(!r||wt(a,b,c,r)>2**r)return false;
 let k=[a,b,c,available,r].join();if(memo.has(k))return false;if(yes.has(k))return true;if(++checked>3000000){over=true;return false;}
 let seen=new Set(),cand=[];
 for(let j=0;j<Q.length;j++)if(available&(1<<j)){
  let p=QD[j];if(seen.has(p))continue;seen.add(p);
  if(!(p&(a|b|c))||!(~p&(a|b|c)))continue;
  let x=[a&p,(b&p)|(a&~p),(c&p)|(b&~p)],y=[a&~p,(b&~p)|(a&p),(c&~p)|(b&p)];
  let u=wt(...x,r-1),v=wt(...y,r-1);if(Math.max(u,v)>2**(r-1))continue;
  if(v>u)[x,y]=[y,x];cand.push([Math.max(u,v),j,x,y]);
 }
 for(let [u,j,x,y] of cand.sort((X,Y)=>X[0]-Y[0])){let B=available&~(1<<j);if(solve(...x,B,r-1)&&solve(...y,B,r-1)){yes.set(k,j);return true;}if(over)return false;}
 memo.set(k,0);return false;
}
const found=solve(-1,0,0,full,n);return [found,checked,over,yes.size,Q,found?[...yes]:[]];
})(7,12);
if(shallow[0]||shallow[2]||shallow[1]!==11504)throw Error("shallow lower bound");
function verify(Z,Q,table){
const M=new Map(table), F=Z.map(([, ,r])=>{const A=[r];for(let t=0;t<2;t++)A.push(A[t].slice(1).map((x,j)=>Math.abs(x-A[t][j])));return Q.map(([d,i])=>A[d][i]&1);});
const masks=Q.map((_,j)=>F.reduce((m,t,i)=>m|(t[j]<<i),0));
let n=0,leaves=0;
function go(a,b,c,A,r){
 const U=(a|b|c)>>>0;if(!U)throw Error("empty");
 if((U&(U-1))===0){leaves++;n=Math.max(n,12-r);return;}
 let j=M.get([a,b,c,A,r].join());if(j===undefined||!(A&(1<<j))||r<=0)throw Error("policy");
 for(let p of [masks[j],~masks[j]]){const x=a&p,y=(b&p)|(a&~p),z=(c&p)|(b&~p);if(x||y||z)go(x,y,z,A&~(1<<j),r-1);}
}
go(-1,0,0,(1<<Q.length)-1,12);return [n,leaves];
}
const lanes=[[[0,0,[0,0,0,0,0,1,0]],[0,0,[1,0,0,0,0,0,1]],[0,0,[0,1,0,0,0,0,0]],[0,0,[1,1,0,0,0,1,1]],[0,0,[0,0,1,0,0,1,1]],[0,0,[1,0,1,0,0,0,0]],[0,0,[0,1,1,0,0,0,1]],[0,0,[1,1,1,0,0,1,0]],[0,0,[0,0,0,1,0,1,0]],[0,0,[1,0,0,1,0,0,1]],[0,0,[0,1,0,1,0,0,0]],[0,0,[1,1,0,1,0,1,1]],[0,0,[0,0,1,1,0,1,1]],[0,0,[1,0,1,1,0,0,0]],[0,0,[0,1,1,1,0,0,1]],[0,0,[1,1,1,1,0,1,2]],[0,0,[0,0,0,0,1,0,1]],[0,0,[1,0,0,0,1,1,0]],[0,0,[0,1,0,0,1,1,1]],[0,0,[1,1,0,0,1,0,0]],[0,0,[0,0,1,0,1,0,0]],[0,0,[1,0,1,0,1,1,1]],[0,0,[0,1,1,0,1,1,0]],[0,0,[1,1,1,0,1,0,1]],[0,0,[0,0,0,1,1,0,1]],[0,0,[1,0,0,1,1,1,2]],[0,0,[0,1,0,1,1,1,1]],[0,0,[1,1,0,1,1,0,0]],[0,0,[0,0,1,1,1,0,0]],[0,0,[1,0,1,1,1,1,1]],[0,0,[0,1,1,1,1,1,0]],[0,0,[5,5,1,1,1,0,1]]],[[0,0,[0,0,0,0,0,0,0,0,0,0,0,0]],[0,0,[1,2,0,0,0,1,1,1,1,0,0,0]],[0,0,[0,11,0,0,0,1,0,10,0,11,0,0]],[0,0,[1,1,0,0,0,0,1,1,1,1,0,0]],[0,0,[0,0,1,0,0,0,1,0,0,0,1,0]],[0,0,[1,0,1,0,0,1,0,1,1,0,1,0]],[0,0,[0,1,1,0,0,1,1,0,0,1,1,0]],[0,0,[1,1,1,0,0,0,0,1,1,1,1,0]],[0,0,[0,0,0,1,0,0,0,1,0,0,0,1]],[0,0,[1,0,0,1,0,1,1,0,1,0,0,1]],[0,0,[0,1,0,1,0,1,0,1,0,1,0,1]],[0,0,[1,1,0,1,0,0,1,0,1,1,0,1]],[0,0,[0,0,1,1,0,0,1,1,0,0,1,1]],[0,0,[1,0,1,1,0,1,0,0,1,0,1,1]],[0,0,[0,1,1,1,0,1,1,1,0,1,1,1]],[0,0,[1,1,1,1,0,0,0,0,1,1,1,1]],[0,0,[0,0,0,0,1,9,1,9,0,8,0,8]],[0,0,[1,0,0,0,1,0,0,0,1,0,0,0]],[0,0,[0,1,0,0,1,0,1,1,0,1,0,0]],[0,0,[1,1,0,0,1,1,0,0,1,1,0,0]],[0,0,[0,0,1,0,1,1,0,1,0,0,1,0]],[0,0,[1,0,1,0,1,0,1,0,1,0,1,0]],[0,0,[0,1,1,0,1,0,0,1,0,1,1,0]],[0,0,[1,1,1,0,1,1,1,0,1,1,1,0]],[0,0,[0,0,0,1,1,1,1,0,0,0,0,1]],[0,0,[1,0,0,1,1,0,0,1,1,0,0,1]],[0,0,[0,1,0,1,1,0,1,0,0,1,0,1]],[0,0,[1,1,0,1,1,1,0,1,1,1,0,1]],[0,0,[0,0,1,5,1,5,0,2,0,0,1,11]],[0,0,[1,0,1,1,1,0,1,1,1,0,5,1]],[0,0,[0,1,1,1,1,0,0,0,0,1,1,1]],[0,0,[1,1,1,1,1,1,1,1,1,1,1,1]]]];
for(let L of lanes)if(verify(L,found[4],found[5]).join()!=="12,1728")throw Error("literal replay");
```
