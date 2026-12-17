# Exact equality lengths for the joint eleven-wheel deficit

At intercept 1031, the [joint finite deficit](https://github.com/eliottcassidy2000/math/commit/0c1aaae40806b0454b692836f70d6e6ede73bcb5) gives 2T+7W≥2L−18. The equality lengths are **exactly**
`9+11k, 11+11k, 18+11k` for integers k≥0.
In particular length 7, despite being congruent to 18 mod 11, does not attain equality.

For each phase-state vertex, compute the maximum accumulated score 2−2(toggle)−7(waiver) from a free start, allowing the zero-step walk. All vertices carry finite scores by the sharp known inequality, or directly by the convergent relaxation. The maximum potential is 18. A walk reaching score 18 must begin with potential zero, end with potential 18, and follow only **tight** edges, because the sum of edge inequalities telescopes and each individual slack is nonnegative. Conversely such a tight walk attains 18. This reduction prices equality rather than approximating it by independent coordinate minima.

Propagate the whole set of tight-reachable vertices starting at the zero set. The deterministic sequence of sets first repeats from step 8 with period 11; the hit lengths before that repetition are 9,11,18. This certifies the complete length law, not just a bounded scan or assumptions about how to insert extra laps. It describes the projected polynomial wheel and not prime-run lengths.

```js
const replay=()=>{
const D=[0,2,6,8,30,32,36,38],N=[60,62,66,68,-30,-28,-24,-22],P=[3,5,7,11,13],Q=15015;
const norm=x=>((x%Q)+Q)%Q;
const shifts=[];
for(let s=0;s<Q;s++){
 if(!D.every(d=>P.some(p=>(s+d)%p===0)))continue;
 const A=D.reduce((m,d,i)=>m|(P.slice(0,4).some(p=>(s+d)%p===0)?1<<i:0),0);
 const B=N.reduce((m,d,i)=>m|(P.some(p=>(s+d)%p===0)?1<<i:0),0);
 shifts.push([s,A,B]);
}
const f=Array.from({length:Q},(_,j)=>norm(norm(j*j)**2+3*j));
const E=Array.from({length:256},(_,e)=>e).filter(e=>!(e&(e>>4)&15));
const banks=E.map(e=>shifts.filter(([s,a,b])=>(a&(255^e))===(255^e)&&(b&e)===e).map(x=>x[0]));
const adj=E.map((e,i)=>E.map((x,j)=>[x^e,j]).filter(([x])=>x===0||(x&(x-1))===0).map(x=>x[1]));


const d=11,b=1031,R=new Uint16Array(Q);
for(let j=0;j<Q;j++)R[f[j]]|=1<<(j%d);
const M=banks.map(B=>B.reduce((m,s)=>m|R[norm(s-b)],0));
const G=Array.from({length:d},(_,p)=>[p-1,p,p+1,p+2].reduce((s,v)=>s|1<<((v+d)%d),0));
const V=[],A=Array.from({length:891},()=>[]);
for(let p=0;p<d;p++)for(let v=0;v<81;v++)if(!(M[v]>>p&1)){
 const i=81*p+v,k=(p+1)%d;V.push(i);
 for(const z of adj[v])if(!(M[z]>>k&1)){
  const T=Number(v!==z),W=Number(Boolean(T&&((M[v]|M[z])&G[k])));
  A[i].push([81*k+z,2-2*T-7*W]);
 }
}
let pot=new Int16Array(891), stable=false;
for(let it=0;it<V.length;it++){
 let moved=false;for(const v of V)for(const [w,a] of A[v])if(pot[w]<pot[v]+a){pot[w]=pot[v]+a;moved=true;}
 if(!moved){stable=true;break;}
}
const top=Math.max(...pot);if(!stable||top!==18)throw Error("potential");
const T=A.map((L,v)=>L.filter(([w,a])=>pot[w]===pot[v]+a).map(([w])=>w));
let S=V.filter(v=>pot[v]===0),hist=[],seen=new Map();
for(let L=0;;L++){
 const key=S.join(",");if(seen.has(key))return {start:seen.get(key),period:L-seen.get(key),hist};
 seen.set(key,L);if(S.some(v=>pot[v]===top))hist.push(L);
 const N=new Set();for(const v of S)for(const w of T[v])N.add(w);S=[...N].sort((a,b)=>a-b);
}
};const out=replay();if(JSON.stringify(out)!=='{"start":8,"period":11,"hist":[9,11,18]}')throw Error("equality lengths");
```
