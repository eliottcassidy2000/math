# A third Pascal exception can require abandoning the optimal pair

The [two-exception prime census](https://github.com/eliottcassidy2000/math/blob/248a9471dc95ced71e66dc4362722ac178fc8f53/research/gilbreath-final-band-two-exceptions-prime-census.md) found a unique minimizing prime endpoint, 993913. At that endpoint the exact cost for three exceptions is **407**, with nine tied triples, all retaining the two-exception winner. But at the earlier one-exception winner 993893 a greedy extension of its best pair is provably suboptimal: the best extension costs **416**, versus **406** from reoptimizing all three. The unique best triple at that endpoint omits one member of the unique best pair. The [concurrent three-exception search](https://github.com/eliottcassidy2000/math/blob/54a172f7a9c5e4bdbf07e29e05f0e6f893cd71c4/research/gilbreath-upper-half-three-exception-exact-edit-frontier.md) independently certifies 406 and the corresponding output triple; its scope does not include the newer two-exception winner or the 416 greedy restriction.

## Address calculation

Use P=1024 and paired raw XOR targets v_z for z=1,...,P−1, with z=0 free. Let D=sum v_z and F(u)=sum_(z contains u)(2v_z−1), suppressing the free coordinate. If E is a set of named low exceptional addresses, the gain relative to no exceptions is exactly

    sum over nonempty J subset E of (−2)^(|J|−1) F(OR of the addresses in J).

Indeed for each paid lane the parity of the number h of selected submask addresses is (1−(1−2)^h)/2. In particular, after a fixed pair u,v the extra gain of w is

    F(w) − 2 F(w OR u) − 2 F(w OR v) + 4 F(w OR u OR v).

One pass over the remaining addresses therefore gives the exact greedy extension cost without a new transform. It can also construct actual raw witnesses: every wrong paid lane needs exactly one of its two raw bits flipped, while right lanes and the free lane need no edit.

## Results and replay

The three-cost column was obtained by checking all 178,433,024 unordered triples of low addresses at **each** of these four endpoints. The smaller-cardinality optima were checked as well. Each listed score is exact for that endpoint, not a global three-exception census.

| Ending prime | Zero | One | Two | Three | Best extension of any optimal pair |
|---:|---:|---:|---:|---:|---:|
| 406559 | 455 | 447 | 433 | 425 | 425 |
| 993893 | 464 | 434 | 422 | 406 | 416 |
| 993907 | 464 | 434 | 428 | 406 | 418 |
| 993913 | 463 | 437 | 409 | 407 | 407 |

At 993893 the unique two-exception addresses are (325,528). The best extension adds 438, whereas the unrestricted winner is (68,70,528). These are low addresses, so the physical output depth is 1024+address. At 993913 all nine unrestricted winners keep (70,528); the possible third addresses are 175,238,239,366,382,494,880,884,888. The intervening prime 993907 also attains 406, now with unique triple (69,70,528); even the best extension of its 12 optimal pairs costs 418. Across these neighboring endpoints, 993913 wins with two exceptions, but both earlier endpoints do better with three. Adding exception budgets need not preserve nested optima, even at a fixed physical endpoint.

```js
console.log((()=>{

const P=1024,N=1000000, B=new Uint8Array(N+1),p=[];
for(let i=2;i<=N;i++)if(!B[i]){if(i>2)p.push(i);if(i*i<=N)for(let j=i*i;j<=N;j+=i)B[j]=1;}
const g=p.slice(1).map((q,i)=>((q-p[i])/2)&1);
function calc(pr){
 const n=p.indexOf(pr)-1;if(n<2*P-1)throw Error("endpoint"); 
 const F=new Int16Array(P), v=new Uint8Array(P);
 let D=0;for(let z=1;z<P;z++){v[z]=g[n-z]^g[n-P-z];D+=v[z];F[z]=2*v[z]-1;}
 for(let b=1;b<P;b*=2)for(let u=0;u<P;u++)if(!(u&b))F[u]+=F[u|b];
 let top=[{gain:0,sets:[[]]},{gain:0,sets:[]},{gain:0,sets:[]},{gain:0,sets:[]}], byPair=new Int16Array(P*P);
 const push=(k,gain,L)=>{let a=top[k];if(gain>a.gain){a.gain=gain;a.sets=[L];}else if(gain===a.gain)a.sets.push(L);};
 for(let u=0;u<P;u++)push(1,F[u],[u]);
 for(let u=0;u<P;u++)for(let w=u+1;w<P;w++){let a=u|w, z=F[u]+F[w]-2*F[a];push(2,z,[u,w]);byPair[u*P+w]=z;}
 let triple=0;
 for(let u=0;u<P;u++)for(let w=u+1;w<P;w++){
   const a=u|w,z=byPair[u*P+w];
   for(let t=w+1;t<P;t++){
    const gain=z+F[t]-2*F[t|u]-2*F[t|w]+4*F[t|a];
    if(gain>=top[3].gain)push(3,gain,[u,w,t]); triple++;
   }
 }
 function physical(S){let e=0;for(let z=1;z<P;z++){let c=v[z];for(const u of S)if((z&u)===u)c^=1;e+=c;}return e;}
 for(let k=1;k<=3;k++)if(!top[k].sets.every(S=>physical(S)===D-top[k].gain))throw Error("mismatch");
 const fixed=top[2].sets.map(pair=>{let cost=P;for(let w=0;w<P;w++)if(!pair.includes(w))cost=Math.min(cost,physical([...pair,w]));return {pair,cost};});
 const E=top.map(({gain,sets})=>({cost:D-gain,count:sets.length,sets:sets.slice(0,20)}));return {pr,triple,D,E,fixed};
}
return [406559,993893,993907,993913].map(calc);
})());
```
