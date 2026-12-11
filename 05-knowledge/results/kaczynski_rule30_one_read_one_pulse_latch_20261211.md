# One read and one pulse latch Rule 30 in eleven ticks

2026-12-11. [Gauss's adaptive-sensor analysis](gauss_rule30_latch_adaptive_sensors_strict_vs_preassigned_20261211.md) distinguishes where and when information is read. With just one allowed pulse, which [does not work open-loop on six cells](kaczynski_rule30_one_pulse_wide_latch_sharp22_20261211.md), a single read gives a compact controller:

**Read cell 1 before tick 1. Pulse immediately if it is 0, otherwise never pulse. Keep the input zero thereafter.**

This forces the permanent 101 prefix by tick 11 on every strip of width at least six and against every right-input sequence. On the six-cell adversarial crop, it is the unique winning one-read schedule and branch choice at tick 11. The exact one-pulse read frontier is: no controller by tick 8; five reads at tick 9; four at tick 10; one at every later tick. No one-pulse controller can work at width 3, 4, or 5 in that boundary model, even with complete state information. These lower bounds are crop statements, not restrictions on controllers that can read larger strips.

## Replay

With a single read, its site and time must be predetermined, as there was no earlier information. A previous pulse would make the read useless, so both fibers before the read are obtained by applying the same zero-input word. At the read the two fibers may independently choose their fixed pulse/no-pulse schedules. The first replay counts exactly one successful schedule and all of its winning branch choices.

```js
const W=6,N=1<<W,H=N>>1,M=N-1;
const states=Array.from({length:N},(_,i)=>i);
const bits=states.map(i=>1n<<BigInt(i)), ix=new Map(bits.map((b,i)=>[b,i]));
const mask=states.reduce((s,i)=>s|bits[i],0n);
const G=states.reduce((s,i)=>(i&7)===5?s|bits[i]:s,0n);
const ones=Array.from({length:W},(_,i)=>states.reduce((s,j)=>j>>i&1?s|bits[j]:s,0n));
const rows=[0,1].map(L=>states.map(s=>{
  const y=(((s<<1)|L)^(s|(s>>>1)))&M;
  return bits[y]|(s&H?0n:bits[y^H]);
}));
function step(S,L){
  let T=0n;while(S){let b=S&-S;S^=b;T|=rows[L][ix.get(b)];}return T;
}
const good=S=>!(S&~G);
let before=mask,wins=[];
for(let t=0;t<11;t++,before=step(before,0)) for(let i=0;i<W;i++){
  const B=[before&~ones[i],before&ones[i]], choices=B.map(S=>{
    const C=[];for(let j=t-1;j<11;j++){
      let T=S;for(let k=t;k<11;k++)T=step(T,+(k===j));
      if(good(T))C.push(j===t-1?-1:j);
    }return C;
  });
  if(choices.every(x=>x.length))wins.push([t,i+1,...choices]);
}
if(JSON.stringify(wins)!=="[[0,1,[0],[-1]]]")throw Error("single read");
const full=[[G,G]];
for(let h=1;h<=11;h++){
  const a=[G,G];for(let p=0;p<=1;p++)for(const s of states)
    for(let L=0;L<=p;L++)if(!(rows[L][s]&~full[h-1][p-L]))a[p]|=bits[s];
  full.push(a);
}
const memo=new Map;
function win(S,h,p,r){
  if(good(S))return true;
  if(!h||(S&~full[h][p]))return false;
  if(!p)return true;
  r=Math.min(r,h);
  const key=[S,h,p,r].join(",");
  if(memo.has(key))return memo.get(key);
  const act=(B,k)=>win(step(B,0),h-1,p,k)||win(step(B,1),h-1,0,k);
  let yes=act(S,r);
  if(r&&!yes)for(const C of ones){
    const A=S&~C,B=S&C;
    if(A&&B&&act(A,r-1)&&act(B,r-1)){yes=true;break;}
  }
  memo.set(key,yes);return yes;
}
for(const [h,r] of [[8,9],[9,5],[10,4],[11,1]]){
  if(win(mask,h,1,r)!==(h>8)||win(mask,h,1,r-1))throw Error("frontier");
}
for(let w=3;w<=5;w++){
  const n=1<<w,m=n-1,hi=n>>1,S=Array.from({length:n},(_,i)=>i);
  const J=new Set(S.filter(s=>(s&7)===5));let A=[J,J];
  for(;;){
    const B=A.map(U=>new Set(U));
    for(const s of S)for(let p=0;p<=1;p++)for(let L=0;L<=p;L++){
      const y=(((s<<1)|L)^(s|(s>>>1)))&m;
      if(A[p-L].has(y)&&((s&hi)||A[p-L].has(y^hi)))B[p].add(s);
    }
    if(B.every((b,i)=>b.size===A[i].size))break;A=B;
  }
  if(A[1].size!==({3:1,4:15,5:31}[w])||A[1].has(0))throw Error("thin crop");
}
```

The full-information set is only a negative prune for partial observations, except when there is no pulse left: then every action is prescribed and all single-row tests must succeed under the same all-zero suffix. The thin-crop test reaches a genuine fixed point, not a finite horizon cutoff.
