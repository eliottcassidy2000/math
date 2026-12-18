# Width eleven needs height at least 76 for period 256

Extending the [periodic-prefix replay](https://github.com/eliottcassidy2000/math/blob/d9e2ebcbbf909045f85fc84b93856e7d2b2dd2ec/research/gilbreath-moving-fronts-period-64-and-minimum-heights-replay.js) past [width ten](https://github.com/eliottcassidy2000/math/blob/45c9fdc734985e619df8ace7da48872e6cdcec12/research/gilbreath-ten-moving-fronts-period128-minimum52.md), the exact search excludes eventual period 256 through height 75 at width eleven. It does not assert attainment at 76.

For the one-period return F, F²(x)−x is nonincreasing by the Lipschitz property. Its zeros form an integer interval; binary search gives both endpoints. On that interval F is an isometry because |x−y|=|F²(x)−F²(y)|≤|F(x)−F(y)|≤|x−y|. Thus it is either the identity or the reflection. Discard the whole interval if it is an identity and doubling is mandatory; for a reflection enumerate the lower member of each 2-cycle, since its partner is the same orbit one prefix period later. Height never grows, so testing periodic states suffices. A maximal period at width eleven requires the maximal period at each prefix of width at least five, since every later step at most doubles it.

```js
function scan(M,K,limit=6e6){
 const nxt=(a,b)=>Math.abs(Math.abs(a-b[0])-Math.abs(b[0]-b[1]));
 let R=[];for(let a=0;a<=M;a++)for(let b=0;b<=(a||M);b++)R.push({p:1,a:[a],b:[b],ini:[a,b]});
 let rep=[];
 for(let k=3;k<=K;k++){
 let S=[],max=0,best,c={};
 for(const v of R){let p=v.p;
 const F=x=>{for(let t=0;t<p;t++)x=Math.abs(Math.abs(x-v.b[t])-Math.abs(v.b[t]-v.a[t]));return x;};
 const delta=x=>F(F(x))-x;let lo=0,hi=M;
 while(lo<hi){let mid=(lo+hi)>>1;if(delta(mid)>0)lo=mid+1;else hi=mid;}
 const L=lo;if(delta(L)!==0)continue;hi=M;
 while(lo<hi){let mid=(lo+hi+1)>>1;if(delta(mid)<0)hi=mid-1;else lo=mid;}
 const U=lo;if(k>=6&&F(L)===L)continue;
 for(let x=L;x<=U;x++){let y=F(x);if(y<x)continue;let h=y===x?p:2*p;if(k>=5&&h!==(1<<(k-3)))continue;if(k===K)return [{k,max:h,best:[...v.ini,x],len:1}];let aa=new Int16Array(h),bb=new Int16Array(h),q=x;
 for(let t=0;t<h;t++){let j=t%p;aa[t]=v.b[j];bb[t]=q;q=Math.abs(Math.abs(q-v.b[j])-Math.abs(v.b[j]-v.a[j]));}
 let ni=[...v.ini,x];if(h>max){max=h;best=ni;}c[h]=(c[h]??0)+1;S.push({p:h,a:aa,b:bb,ini:ni});if(S.length>limit)throw Error('limit');}
 }
 rep.push({k,max,best,c,len:S.length});R=S;
 }
 return rep;
}

if(scan(75,11).at(-1).len!==0)throw Error("a period-256 state");
```

This is the synthetic zero corridor, not a prime-derived bound.
