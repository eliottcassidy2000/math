# Four frontier blocks need 1.782 trillion of span, and five need more than eight trillion

**FINITE-EXACT, original span-292 tapes only.** Continue [Littlewood's three-block hypergraph gate](littlewood-gilbreath-three-frontier-blocks-hypergraph-gate.md) for the original 46-gap cap-ten forward tapes A,B (offset 78 or 82) and their reflections. This is not about the enlarged alphabet that includes the [span-294 tape](weil-gilbreath-mixed-span-frontier-prime-wheel-hypergraph.md).

* Four starts first pass every pairwise wheel at separation **271,727,115,660**. There are eight sharp pairwise arrangements; all eight fill exactly the primes **41,43,53,59** on the full four-way check.
* Demanding that **every triple** pass raises the first-to-last distance to **1,782,958,217,040**. At that first distance all eight arrangements already pass the full four-way wheel. Thus the triple test is sharp for this particular minimum; this does not say that every triple-compatible four-tuple is compatible.
* **No five starts** fit in any first-to-last span at most **8,000,000,000,000** on the full wheel.

The sharp four-way forward arrangements have offsets
`0, 909549630990, 1203362940780, 1782958217040`,
with types (A, A/B, A, A/B); the other four are their reflected and order-reversed copies. The sharp pairwise-only arrangements are (B,A,A/B,A/B) at offsets `0,51757545840,159065216310,271727115660`, and their reflections.

For actual prime starts above 233, any simultaneous occurrence must pass the corresponding union test, since none of its primes can equal any of the rejecting wheel primes. In particular at most **four** occurrences of the original frontier tapes can start inside any interval of length eight trillion above this cutoff. The minimum four-way arrangement is only a congruence witness, not an occurrence. The finite pair and triple results thus give an actual upper count without assuming any distribution of such starts.

## Replay (JavaScript)

Each orientation has one forced start class modulo M=223092870. Translate the first start to zero. For each anchor type list the compatible pairs to its right, keeping both the time and the new type. Every multi-block arrangement is a subset of one such list. At most 47n sites can occur with n blocks, so primes larger than 47n cannot reject. Primes through 23 are already enforced by the forced classes; in the translation frame each block misses the same small-prime residue. In the full recursion prune whenever the current union fills a wheel, because adding vertices cannot restore a missing residue.

```js
const A=[0,10,12,16,18,28,30,36,40,42,46,52,60,66,72,78,88,96,100,106,112,120,130,138,148,156,166,168,178,186,196,198,208,210,220,228,238,240,250,252,256,262,270,276,280,282,292], B=A.map(x=>x===78?82:x);
const rev=a=>a.map(x=>292-x).reverse(), C=[A,B,rev(A),rev(B)];
const M=223092870, a0=[148333291,148333291,74759287,74759287];
const P=[];
for(let p=24;p<=235;p++){
  let yes=true;for(let q=2;q*q<=p;q++)if(p%q===0){yes=false;break;}
  if(yes)P.push(p);
}
const F=P.map(p=>(1n<<BigInt(p))-1n);
const H=P.map(p=>C.map(a=>Array.from({length:p},(_,h)=>
    a.reduce((s,x)=>s|(1n<<BigInt((x+h)%p)),0n))));
const reject=(K,t)=>K.reduce((v,[i,h])=>v|H[t][i][h%P[t]],0n)===F[t];
const ok=K=>!P.some((p,t)=>p<=47*K.length&&reject(K,t));
function run(n,k,cap){
  let best=Infinity,winners=[];
  function valid(K){
    if(K.length<=k)return ok(K);
    for(let j=0;j<K.length;j++)if(!valid(K.filter((_,i)=>i!==j)))return false;
    return true;
  }
  for(let i=0;i<4;i++){
    const first=[i,0], E=[];
    for(let j=0;j<4;j++) for(let h=((a0[j]-a0[i]+M)%M)||M;h<=cap;h+=M)
      if(ok([first,[j,h]]))E.push([j,h]);
    E.sort((a,b)=>a[1]-b[1]);
    for(const last of E){
      if(last[1]>best)break;
      const G=E.filter(x=>x[1]<last[1]&&ok([x,last])), S=[first,last];
      function f(l){
        if(S.length===n){
          if(last[1]<best){best=last[1];winners=[];}
          winners.push(S.slice().sort((a,b)=>a[1]-b[1]));return;
        }
        for(let j=l;j<=G.length-(n-S.length);j++){
          if(S.some(x=>x[1]===G[j][1]))continue;
          S.push(G[j]);if(valid(S))f(j+1);S.pop();
        }
      }
      f(0);
    }
  }
  return {best,winners};
}
for(const [k,want] of [[2,271727115660],[3,1782958217040],[4,1782958217040]]){
  const r=run(4,k,want);
  if(r.best!==want||r.winners.length!==8)throw Error("four starts "+k);
  if(k===2&&r.winners.some(K=>String(P.filter((p,t)=>p<=188&&reject(K,t)))!=="41,43,53,59"))
    throw Error("four blockers");
}
if(run(5,5,8000000000000).winners.length)throw Error("five starts");
```

With distinct outside CRT guards for unwanted sites inside the disjoint windows, the sharp admissible four-block arrangements would yield actual consecutive-prime blocks under Dickson's conjecture, exactly as in the earlier pair and triple reductions. No such conjecture is needed for the packing lower bounds.
