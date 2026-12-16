# Counting all minimum-78 dyadic returns and their terminal-parity veto

The [1,024-gap wheel-78 construction](https://github.com/eliottcassidy2000/math/blob/26c486a112955a95e94fd8f05a7c5af74ae0f2d2/research/ramanujan-gilbreath-wheel78-dyadic-reset-and-final-gap-parity.md) scanned rotations of one tape. Here the count ranges over **all** one-turn 1,024-gap tapes using the minimum 314 gaps of 78 on the normalized 5005-wheel (steps 1,2,13). A rotation is marked when its preceding gap-4 wheel condition and its following gap-6 condition both pass. These are wheel words, not consecutive-prime collars.

## Count with the tight-edge carrier

The [all-turn dual bound](https://github.com/eliottcassidy2000/math/blob/7ec70169744cdb6fdd71c75f9937d352a47ba8fd/research/gilbreath-wheel78-all-turns-exact-pareto-frontier.md) gives 314 long gaps per turn, and equality forces every edge to be tight. At the [two-port cut](https://github.com/eliottcassidy2000/math/blob/c2452c7b944da67722c0980b9509b77243a2e8ee/research/gilbreath-wheel78-two-port-transfer-no-multiturn-discount.md), the possible landings are 47 and 51. On the tight graph no path from 47 transfers back to either landing. Thus each one-turn minimum-long cycle has a unique root at 51, with incoming gap 13. The acyclic count from this root to its one-period translate gives exactly the lengths 848,…,1032 without holes.

At length 1,024 the exact number of rooted words is
```
45990401578031310945628549153157569460091032863034047337594880
```
The number of marked instances by preceding (cyclic last) gap parity is
```
odd  11153662103834177366627208698478543762901603389345462307019292672
even 2891219116164015650930504079306562168327123661095930643299172352
```
The even share is **20.58557…%**, a different census from the 72 of 317 rotations of a single witness. A word with multiple marks contributes once per mark. In the recurrence, keep the word count, count whose most recent step was even, and accumulated odd/even mark counts. On a legal marked unit edge the previous-parity counts are exactly the additional numbers of marks.

## A veto that survives later than one dyadic block

At cyclic length P, the normalized absolute-difference tape with cap 13 vanishes by 4P: reduction mod 2 gives the nilpotent cyclic Pascal rule at power-of-two length P, so every P rows add another factor of 2 to the whole row, while the cap never increases. This does not assert extinction by the first P rows.

As in the phase calculation above, keep adjacent integer normalized companions U,V, starting at 0,1. The even raw seam is 2U+4V. After P taps U mod 2 is the last top gap mod 2 by binomial hockey-stick, and all further taps are even, preserving that parity. Once the interior dies the seam is constant. For an even last gap U is even and V=U±1, hence this constant is ±4 mod 12. It cannot be 0 or 2, the only constants that can leave odd wall value 1 permanently. Thus **every even-marked instance is vetoed**, even if it takes more than 1,024 rows to extinguish the interior. Odd marks pass this residue obstruction but need not reset permanently: their terminal seam may exceed 2.

```js

const M=5005, S=[1,2,13], legal=x=>[5,7,11,13].every(p=>x%p),V=Array.from({length:M},(_,i)=>i).filter(legal);
const edges=V.flatMap(x=>S.filter(s=>legal((x+s)%M)).map(s=>[x,(x+s)%M,s,+(s===13)]));
function test(A,B,Z){
 const h=new Int32Array(M),src=new Int32Array(M).fill(-1);let prev=-1,depth=0;
 for(let kk=0;kk<V.length;kk++){prev=-1;for(let i=0;i<edges.length;i++){const [u,v,s,l]=edges[i],c=M*(A+B*l)-Z*s;if(h[v]>h[u]+c){h[v]=h[u]+c;prev=v;src[v]=i;}}
 depth=kk+1;if(prev===-1)return{ok:true,depth,min:Math.min(...h),h};}
 let x=prev;for(let i=0;i<V.length;i++)x=edges[src[x]][0];let t=x,G=[],sumS=0,sumL=0;do{let e=edges[src[x]];G.push(e);sumS+=e[2];sumL+=e[3];x=e[0];}while(x!==t);
 return {ok:false,depth,L:G.length,k:sumL,turns:sumS/M,G:G.reverse()};
}

function lengths(){
 const h=test(0,1,314).h,B=51,end=B+M,cut=38+M;
 const V=Array.from({length:M},()=>[]);for(let [u,v,s,l] of edges)if(h[v]===h[u]+M*l-314*s)V[u].push(s);
 const Q=Array.from({length:end+1},()=>new Map());
 Q[B].set(0,[1n,0n,0n,0n]);
 for(let u=B;u<=cut;u++){
  const eligible=legal((u+3336)%M);
  for(let s of V[u%M]){
   const v=u+s;if(v>cut&&(u!==cut||s!==13))continue;
   for(let [l,[n,e,odd,even]] of Q[u]){let arr=Q[v].get(l+1);if(!arr)Q[v].set(l+1,arr=[0n,0n,0n,0n]);
    arr[0]+=n;if(s===2)arr[1]+=n;
    arr[2]+=odd;arr[3]+=even;
    if(eligible&&s===1){arr[2]+=n-e;arr[3]+=e;}
   }
  }
 }
 return Q[end];
}
const cert=test(0,1,314);if(!cert.ok)throw Error("no dual");
const tight=Array.from({length:M},()=>[]);for(const [u,v,s,e] of edges)
 if(cert.h[v]===cert.h[u]+M*e-314*s)tight[u].push(s);
let f=Array(M+60).fill(0n);f[47]=1n;
for(let u=47;u<=M+38;u++)for(const s of tight[u%M])
 if(u+s<=M+38)f[u+s]+=f[u];
for(const v of [47,51])if(tight[v-13].includes(13)&&f[M+v-13])
 throw Error("unexpected optimal transfer from 47");
const tab=lengths(),y=tab.get(1024);
if(tab.size!==185||Math.min(...tab.keys())!==848||Math.max(...tab.keys())!==1032)throw Error("length range");
if([y[0],y[2],y[3]].map(String).join("|")!=="45990401578031310945628549153157569460091032863034047337594880|11153662103834177366627208698478543762901603389345462307019292672|2891219116164015650930504079306562168327123661095930643299172352")throw Error("count");

```

This distinguishes a necessary phase test from a proved reset, and makes no assertion about prime realization or the leading prime-2 wall.
