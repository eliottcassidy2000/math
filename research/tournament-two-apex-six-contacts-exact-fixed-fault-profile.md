# Exact fixed fault budget on the two-apex six-contact block

For the [known mutual arc model](https://github.com/eliottcassidy2000/math/blob/6bdcae63a00afb93d04c9ee3ea0408391dfc8614/research/tournament-two-apex-full-mod4-bank-exact-distance.md), three old columns give six unknown arcs and fifteen available mod-four probes. Exact minima for fixed distinct probes are:

| Required distance | Minimum queries | Number of optimal banks |
|---:|---:|---:|
|1|6|2236|
|2|7|72|
|3|11|300|
|4|12|1|

Thus one wrong reply can be corrected with eleven, not all fifteen, fixed probes. The unique minimum distance-four bank uses **all twelve pair sums and no rectangle sums**. The rectangle sum is valuable to [clean adaptive decoding](https://github.com/eliottcassidy2000/math/blob/4cf11764f7c9106bab01549e333ccf8805c8cb7b/research/tournament-two-apex-four-by-two-mean-and-asymptotic-bank.md); it is unnecessary in this smallest maximally robust fixed bank.

**Exact certificate.** Write every nonzero difference of two binary rectangles as a signed ternary word. Every such signed word is realizable. For each word mark the probes whose coefficient sum is nonzero mod four. The distance of a selected bank is the minimum intersection size over those masks. Enumerate the 2^15 banks, both for the minimum and for the counts at that minimum. This is distinct-address fixed decoding with trusted old arcs and trusted mutual arc, not the optimal adaptive tree or an untrusted anchor model.

~~~js
function probes(k,r){const E=[];for(let i=0;i<k+r;i++)for(let j=i+1;j<k+r;j++)if(j>=k&&i<k)E.push([i,j]);const M=new Set();for(let i=0;i<k+r;i++)for(let j=i+1;j<k+r;j++)for(let a=0;a<k+r;a++)for(let b=a+1;b<k+r;b++)if(new Set([i,j,a,b]).size===4){let p=0;for(let e=0;e<E.length;e++){let [x,y]=E[e];if(([i,j].includes(x)&&[a,b].includes(y))||([i,j].includes(y)&&[a,b].includes(x)))p|=1<<e;}if(p)M.add(p)}return [...M];}
const pc=x=>{let z=0;while(x){x&=x-1;z++;}return z;};
let Q=probes(3,2),D=[];
for(let a=1;a<729;a++){let x=a,p=0,m=0;for(let j=0;j<6;j++,x=(x/3)|0){if(x%3===1)p|=1<<j;if(x%3===2)m|=1<<j;}
let d=0;for(let j=0;j<Q.length;j++)if((pc(Q[j]&p)-pc(Q[j]&m))%4)d|=1<<j;D.push(d);}
let best=[0,0,0,0,0],C=[0,0,0,0,0],W=[];
for(let R=1;R<1<<15;R++){let n=pc(R),d=Math.min(...D.map(x=>pc(R&x)));for(let h=1;h<=d;h++){if(!best[h]||n<best[h]){best[h]=n;C[h]=0;W[h]=R;}if(n===best[h])C[h]++;}}
const all=()=>{let h=[0,0,0,0,0];for(let R=1;R<1<<15;R++){let n=pc(R);if(!best.includes(n))continue;let d=100;for(let a of D)d=Math.min(d,pc(R&a));for(let j=1;j<=d;j++)if(n===best[j])h[j]++;}return h};console.log({best,C:all(),W});
~~~
