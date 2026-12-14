# A shallow exact checkpoint and true parity fund the next-gap cooling proof

The [running-cap frontier](https://github.com/eliottcassidy2000/abstract-structures/blob/e2b8e3a3008a9ad45974d00659b39e02b7ed9da9/cards/marked-ray-escape/gilbreath-running-cap-cooling-frontier.md) keeps earlier cooling charges when a bigger gap arrives. Use the actual incoming gap in two more ways: its parity fixes the new parity edge, and its size fixes an exact arrival at one shallow checkpoint. The checkpoint need not be anywhere near the wall.

## The hybrid certificate

Work on half-gaps in the even interior. At a prefix write a_0,…,a_(n−1) for its even right-edge drivers after dividing by two; the previous wall is 1, not part of a. Suppose the old driver is binary (0 or 1 on this scale) from depth C through n−1. For new half-gap g, the new half-height u_0=g and u_(j+1)=|u_j−a_j|. Its parity vector is computed exactly by u_(j+1) mod 2 = (u_j mod 2) XOR (a_j mod 2). One update on the real gap transports the whole parity edge. This is stronger than the relaxed inverse-Pascal minimum when the succeeding gaps are already available for their magnitudes; it no longer certifies all gap residues in a cap simultaneously.

Retain exact drivers only through a fixed shallow depth D<n, along with the old edge's parities and C. There are two branches:

* If D≥C, compute u_D exactly. If u_D≤1, all new heights thereafter stay binary, and the exact shallow suffix can locate an earlier certified cutoff. Otherwise launch from u_D and spend u_D−1 ones among the old binary drivers at depths ≥D. Beyond this start zeros have no effect, and every one subtracts one until the arrival becomes binary.
* If D<C, bound u_C by the maximum half-gap seen so far (all old drivers have that bound as well). Spend at most that maximum minus one from the old binary drivers starting at C.

If the budget is paid by depth n, the new even value before the wall is 0 or 2 on the original scale. Its final absolute difference with the old 1 is 1. The depth where the budget is paid becomes the next certified binary cutoff. At no stage do we compute the new odd wall gate or read it as data. The fixed-D-only branch uses O(D) work per append; it does not even need the parity vector.

## Actual consecutive-prime checks, with no new wall heights read

In the two Euler fixtures, using actual parity and the running cap but no extra exact depths (D=0) certifies 117 successors from 38,873 and 204 from 84,047. At D=32 this becomes 246 and 411 respectively. At D=64 the checkpoint branch itself certifies 6,000 in each fixture (through 105,899 and 154,061 respectively); no deep parity spending is needed in those two 6,000-update runs.

For the longer experiment start at 38,873, where the old wall is 1 and the old even right edge is binary from depth 3. The smallest **uniform fixed checkpoint for the checkpoint-only variant** through prime 7,999,993 is **134**. Depth 133 has half-height 2 at prime 7,623,457. At depth 134 every launch in the tested range is binary. This certifies **535,681 consecutive successors** after the startup prime using only shallow rows. Minimality for this particular variant follows from binary propagation: if a smaller depth had been binary on every update, every larger depth would also have been binary on every update. It is not a lower bound for the hybrid parity variant or other observers.

A fixed checkpoint must eventually fail: [the actual Pintz hot-seam argument](https://github.com/eliottcassidy2000/math/blob/832a7dd7a9b113296c52f0e4f2e5308783aadfdb/05-knowledge/results/kaczynski_gilbreath_actual_pintz_two_hot_seam_20261214.md) gives arbitrarily large right-edge heights at any fixed depth. So the finite threshold calls for an adaptive checkpoint and a separate deep mass bound at its failures, not a claim of Gilbreath.

## Archive transfers

[Level-11 mixed integral marks](https://github.com/eliottcassidy2000/math/blob/470cbc4c1fbfbfb423434305b197a026c1db4322/05-knowledge/results/absolute_shtuka_tournament_elliptic_marks_20261209/README.md) suggested retaining one exact integral reading in the same frame as the parities. The [Pisano period dichotomy in the older Fibonacci-Vitali index](https://github.com/eliottcassidy2000/math/blob/7cdc2b9ebb6b02facc8920439576c2c1ed86dcd4/05-knowledge/hypotheses/INDEX.md#L427) suggested not treating a residue recurrence as phase-free when its true phase is already available. The [circulant tournament Hamilton-path position statistic](https://github.com/eliottcassidy2000/math/blob/f26be25da09075a5f5306dcbebbb7632b14d288a/04-computation/consec_palindrome_test.py) suggested distinguishing the physical depth of a read from an unordered count. These are proof-design transfers; this result does not construct an absolute shtuka or solve Chan–Pak.

## Replay

The first program is the shallow-plus-parity experiment. The second uses only the first 257 even half-edge heights, verifies the exact fixed threshold, and does not see deep wall cells after startup. The long replay uses 16-bit cells; the largest launch observed can be bounded directly on the sieve tape, and the absolute folds cannot increase the previous maximum.

```js
function primes(end){let a=new Uint8Array(end+1),p=[];for(let j=2;j<=end;j++)if(!a[j]){p.push(j);for(let q=j*j;q<=end;q+=j)a[q]=1;}return p;}
function bank(p,idx){
 let a=[1];
 for(let k=2;k<=idx;k++){let r=[p[k]-p[k-1]];for(let u of a)r.push(Math.abs(u-r.at(-1)));a=r;}
 if(a.pop()!==1)throw Error("old wall");return a.map(x=>x/2);
}
function run(p,idx,b,D,limit){
 let exact=b.slice(0,D+1),par=new Uint8Array(b.length+limit+1),next=new Uint8Array(par.length);par.set(b.map(x=>x%2));
 let C=b.findLastIndex(x=>x>1)+1,H=Math.max(...b),tailMax=C,paid=0,exactStages=0;
 for(let k=0;k<limit;k++){
  let g=(p[idx+k+1]-p[idx+k])/2,n=b.length+k;H=Math.max(H,g);
  if(D>=n)throw Error("keep exact read above wall");
  let ex=[g];for(let j=0;j<D;j++)ex.push(Math.abs(ex[j]-exact[j]));
  let newC;
  if(C<=D&&ex[D]<=1){
    newC=ex.findLastIndex(x=>x>1)+1;exactStages++;
  }else{
    const a=Math.max(C,D),need=(C<=D?ex[D]:H)-1;let q=need,j=a;
    while(j<n&&q>0)q-=par[j++];
    if(q>0)return {k,end:p[idx+k],next:p[idx+k+1],tailMax,paid,exactStages};
    paid+=j-a;newC=j;
  }
  if(newC>n)throw Error("not cooled before the odd wall");
  next[0]=g&1;for(let j=0;j<n;j++)next[j+1]=next[j]^par[j];[par,next]=[next,par];
  exact=ex;C=newC;tailMax=Math.max(tailMax,C);
 }
 return {k:limit,end:p[idx+limit],tailMax,paid,exactStages};
}
const p=primes(600000),out=[];
for(const at of [38873,84047]){
 const i=p.indexOf(at),b=bank(p,i);
 for(const D of [0,8,16,32,64,128,256,512])out.push([at,D,run(p,i,b,D,6000)]);
}
console.log(out);
```

```js
function replay(){
 const lim=8000000,s=new Uint8Array(lim+1),p=[];
 for(let j=2;j<=lim;j++)if(!s[j]){p.push(j);for(let q=j*j;q<=lim;q+=j)s[q]=1}
 const M=256;let a=new Uint16Array(M+1),b=new Uint16Array(M+1),old=0,lastHot=-1,record=[],start=p.indexOf(38873);
 for(let k=2;k<p.length;k++){
   b[0]=(p[k]-p[k-1])/2;for(let i=0;i<Math.min(old,M);i++)b[i+1]=Math.abs(b[i]-a[i]);
   if(k>=start)for(let i=M;i>lastHot;i--)if(b[i]>1){lastHot=i;record.push([k,p[k],i,b[i]]);break;}
   [a,b]=[b,a];old++;
 }
 let d=[1];for(let k=2;k<=start;k++){let e=[p[k]-p[k-1]];for(let v of d)e.push(Math.abs(e.at(-1)-v));d=e;}
 if(d.pop()!==1)throw Error("initial wall");
 const C=d.findLastIndex(v=>v>2)+1;
 return {p:p.length,last:p.at(-1),start,appends:p.length-1-start,C,D:lastHot+1,record};
}
const r=replay();if(r.last!==7999993||r.appends!==535681||r.C!==3||r.D!==134||r.record.at(-1).join()!=='516042,7623457,133,2')throw Error('fixed-checkpoint scan');console.log(r);
```
