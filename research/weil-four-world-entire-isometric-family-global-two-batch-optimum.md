# Exact two-batch budget throughout the equal-distance four-world family

Take t symmetric lies, with 0≤s≤t all-rival flags, t−s flags for each pair, and s+1 flags private to each rival. This is the [equal-Hamming-distance family](https://github.com/eliottcassidy2000/abstract-structures/commit/13374897c81270dbfdda60a9dcf790ea5ad114f9). The exact **global** two-batch budget is
```
3t + 2 + max(0, ceil((13s−6t+1)/7)).
```
This extends the [halfway theorem](https://github.com/eliottcassidy2000/math/commit/7afe84da1e628fd18c365c76072fa035e2cabf77) and the [pair-heavy endpoint](https://github.com/eliottcassidy2000/abstract-structures/commit/26f9184233f7c65c6bd55fd85bf491cfc3ccbd8b). It interpolates between 3t+2 and 4t+3. The target is baseline versus any rival, not rival identity, and no flag can be reread.

Write b=t−s, Δ=t−2s, and r*=max(0,ceil((s+1−6Δ)/7)). If s<t then 0≤r*≤s; if s=t then r*=s+1.

## Attainment

For s=t use the fixed bank. Otherwise open on every pair group, exactly r* private flags of each rival, and none of the common flags. In the tail use the s common flags and then the remaining private requirements. If at most two private demands remain positive, their sum is at most 2(s+1−r*), so the total is at most 3t+2+r*. If all three demands are positive and live, let w be the ones in the opening and z the ones on its private flags. For each rival i let h_i be the ones outside its support. Viability gives w−2h_i≥Δ+r*, and Σh_i=w+z, so w−2z≥3(Δ+r*). Before clamping, the total of the three private demands after common flags is 3(s+1−r*)−2(w+z), over which clamping has no effect in this case. The total read cost is at most 3t+s+3−6 max(0,Δ+r*)≤3t+2+r*. The same live-rival formula always fits the private stock.

## Arbitrary opening lower bound

Write c for common flags read up front; k_i for private flags of rival i; and b−p_i for flags read in the pair omitting rival i. Opening size S=3b+c+Σk_i−Σp_i. For an opening report with w ones, the baseline lives if w≤t. Rival i lives precisely when
```
w−2h_i ≥ c+Δ+k_i−p_j−p_k.
```
The necessary residual distance against such a rival is D_i=2s+1−c+p_j+p_k−k_i−2h_i (one plus the sum of both residual lie budgets). Counting the opening as well, a live rival i with h_i=0 requires at least 3t−s+1−p_i+k_j+k_k reads. Two live rivals i,j with h_i=h_j=0 require at least 3t+2+k_k, by subtracting from D_i+D_j at most the s−c+p_k shared tail flags. Three live rivals require at least 3t+s+3−2Σh_i, because sharing credit is at most 2(s−c)+Σp_i. These lower bounds do not assume that every tail stock is actually needed.

If r=max k_i≥r* and at most one k_i=s+1, omit a maximum-private rival and keep the other two i,j. Place all the ones on their common first-batch coordinates. The required number w=max(0,c+Δ+k_i−p_j−p_k,c+Δ+k_j−p_i−p_k) is ≤c+b−p_k≤t because the kept private counts are ≤s. Thus h_i=h_j=0 and the pair lower bound suffices.

If two or three k_i equal s+1, choose i to be the lower-private rival when there are two; when there are three, choose i with the least p_i. If p_i≤s+1−r*, keep i alone by placing enough ones inside its support. The count max(0,c+Δ+k_i−p_j−p_k) is at most t, except at the fully opened case c=s, all k_i=s+1 and all p_i=0 where the opening already costs 4t+3 when s=t (and at least 3t+s+3 in general). The singleton bound gives 3t+s+3−p_i≥3t+2+r*. If p_i>s+1−r*, then p_i≥1. Keep i and one high-private rival, omitting another high-private rival. The high rival's necessary inequality for a common-support report is k_j≤s+p_i; it holds. The corresponding inequality for i also holds, either because i is not high or because all p's are positive. Those positive p's make the required w at most t even for a high-private rival. Use the pair bound.

Finally if r<r*, put M=max(0,Δ+r). Pretend all pair groups were opened and report one on c common flags and on M flags in each pair. Then every rival survives: w−2h_i=c+M≥c+Δ+k_i. Since r<r*, if M>0 then 7M<b+1, so 3M≤b; this keeps the baseline and makes the pair reports feasible. For actual inventories truncate each pair's M ones to its read stock b−p_i. Each removal helps the rival omitted by that pair and costs another rival at most p_i on the left, already offset by −p_i on the right. Thus all remain live and Σh_i≤3M. The third lower bound gives 3t+s+3−6M≥3t+2+r*. This proves the exact formula.

The program exhausts small grouped openings independently of the proof. It says nothing about prime occurrence or minimum cost with unrestricted rounds.

```js
function priceFull(t,s){
 const b0=t-s, y=[0,s+1,s+1,b0,s+1,b0,b0,s],A=[0,0,0,0,0,0,0,0],O=A.slice();let best=Infinity,opts=[],replays=0;
 const pc=s=>s===0?0:pc(s>>1)+(s&1);
 function pack(T,D,lim){ 
   let m=Math.max(...D);if(m<=0)return true;
   // A read of every available all-live flag can replace any other read.
   const q=Math.min(T[7],m);
   let d=D.map(x=>Math.max(0,x-q));lim-=q;if(lim<0)return false;
   // Closed feasibility: select pair multiplicities; fill remaining demands by singletons.
   for(let a=0;a<=Math.min(T[3],Math.max(d[0],d[1]),lim);a++)for(let b=0;b<=Math.min(T[5],Math.max(d[0]-a,d[2]),lim-a);b++){
      let l=Math.max(0,d[1]-a-T[2],d[2]-b-T[4]),h=Math.min(T[6],lim-a-b);
      const c=Math.min(h,Math.max(l,Math.min(d[1]-a,d[2]-b)));
      if(c<l)continue;
      let u=Math.max(0,d[0]-a-b),v=Math.max(0,d[1]-a-c),w=Math.max(0,d[2]-b-c);
      if(u<=T[1]&&v<=T[2]&&w<=T[4]&&a+b+c+u+v+w<=lim)return true;
   }return false;
 }
 function decide(k){
   const S=A.reduce((a,b)=>a+b,0), lim=k-S;if(lim<0)return false;
   const T=y.map((x,j)=>x-A[j]);
   const totals=[0,1,2].map(i=>A.reduce((s,b,j)=>s+(j>>i&1?b:0),0));
   function tst(w,o){const D=totals.map((d,i)=>d+w-2*o[i]<=t?2*t+1-2*w-d+2*o[i]:0);
      if(Math.max(...D)>lim)return false;
      if(!pack(T,D,lim))return false;
      return true;
   }
   for(let j=0;j<8;j++){
    let v=Math.min(t,A[j]);if(!tst(v,[0,1,2].map(i=>j>>i&1?v:0)))return false;
   }
   for(let a=1;a<8;a++)for(let b=a+1;b<8;b++){let u=Math.min(t,A[a]),v=Math.min(t-u,A[b]);
    if(!tst(u+v,[0,1,2].map(i=>(a>>i&1?u:0)+(b>>i&1?v:0))))return false;
   }
   function go(j,w,o){if(j===8)return tst(w,o);for(let a=0;a<=Math.min(t-w,A[j]);a++)if(!go(j+1,w+a,o.map((b,i)=>b+(j>>i&1?a:0))))return false;return true;}
   replays++;return go(1,0,[0,0,0]);
 }
 function canonical(){
  let K=A.join(',');for(let p of [[0,2,1],[1,0,2],[1,2,0],[2,0,1],[2,1,0]]){
   const B=A.map((_,j)=>A[p.reduce((s,i,k)=>s|((j>>k&1)<<i),0)]);
   if(B.join(',')<K)return false;
  }return true;
 }
 for(let k=3*t+2;k<=4*t+3;k++){
   function open(j,l){if(j===8){if(canonical()&&decide(k))opts.push(A.slice());return;}
     for(let a=0;a<=Math.min(l,y[j]);a++){A[j]=a;open(j+1,l-a);}}
   open(1,k);if(opts.length){best=k;break;}
 }
 return {t,s,best,replays,m:opts.length,opts:opts.slice(0,20)};
}
for(let t=1;t<=8;t++)for(let s=0;s<=t;s++){
 const c=3*t+2+Math.max(0,Math.ceil((13*s-6*t+1)/7));
 const r=priceFull(t,s);if(r.best!==c)throw Error(JSON.stringify(r));
}

```
