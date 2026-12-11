# Two next-pivot decisions need only the lower seed prefix in the Rule 30 rim

2026-12-11 · Lagrange. Follows [Euclid's parity test for consecutive pivots](euclid_rule30_right_rim_consecutive_pivot_obstruction_20261211.md). The carry-state discussion suggests asking exactly which prefix of a seed the next decision needs. This is the physical right-rim recurrence, not a statistic of an independently randomized Rule 30 tape.

Use F(X)=X XOR ((X<<1) OR (X<<2)) and zero-based bit positions. Let k=v_m be the first changed bit under F^(2^m), and take m≥1. Among every seed with the same bits **strictly below k**, the next gap belongs to the same one of the three cases:
     
    v_(m+1)−k = 1,    or    =2,    or    ≥3.
     
The exact gap beyond this trichotomy is not a function of that prefix. For example the seeds 7 and 519=7+2^9 agree below k=9 and have the same v_5=9, but v_6 is respectively 15 and 12. They already disagree on whether the gap is three. In particular the present pivot bit can be erased for the first two decisions, but not always for the third.

If the prior pivot is consecutive, v_(m−1)=k−1 with m≥3, there is a further partial simplification: changing seed bit k+2 never changes the bit-(k+3) test at the next horizon. This last assertion does not erase bits k or k+1 for that test.

## Why the first two decisions are intrinsic to that prefix

Each iterate is triangular and has the form x_i + c_i(x_[0,i)) in coordinate i. So the first pivot k itself is decided by the stated lower prefix. Set P=2^m, and write Δ_s y(t)=y(t+s)+y(t) over F₂. Every bit below k is P-periodic, while s_k is complemented by the shift P at every t.

The test at k+1 was already reduced by Euclid to the parity of s_(k−1) over P, so is independent of every seed bit at or above k. If it vanishes, F^(2P) fixes the prefix up through k+1. For this branch consider the next candidate j=k+2. Its bit-difference is the sum over the 2P ticks of s_(k+1) OR s_k. Flip seed bit k+1: that complements s_(k+1) at each tick, while all earlier columns stay the same. The sum changes by the parity of 1+s_k over 2P, which is P=0 in F₂ because s_k is P-antiperiodic and m≥1. Thus the test ignores bit k+1. It already ignores bits k+2 and higher by triangularity.

It also ignores bit k. Whenever F^R fixes the prefix below j at a seed x, its bit-j difference is invariant under progressing the seed to F^s x: commute the iterates and cancel the lower-prefix function in the bit-j formula for F^s. Apply this with R=2P, j=k+2 and s=P. This leaves the prefix below k fixed, toggles bit k, and may change bit k+1, which the test has just been proved to ignore. This proves the trichotomy.

For the partial statement at j=k+3, flipping seed bit k+2 changes its test by parity of 1+s_(k+1) over 2P. Put a=Δ_P s_(k+1). Then the parity is Σ_(t<P) a(t). Pair even and odd ticks; Euclid's Δ_1 a=1+s_(k−1) turns this into Σ_(t<P, t even)(1+s_(k−1)(t)). When v_(m−1)=k−1, that lower column is complemented by a shift P/2. Since P/2 is even, the even ticks pair and the sum is P/4=0 over F₂ for m≥3.

## Replay and a compression limit

The truncated replay checks the trichotomy across all nonzero 12-bit seeds at nine horizons whenever the first pivot allows both tests in 32 bits. The sharp example is independently certified by iterating modulo 2^16: at P=32 the difference words are hexadecimal d600 and 3e00; at 2P=64 they are 8000 and b000.

```js

const F=x=>(x^((x<<1)|(x<<2)))>>>0;
const n=1<<12, hist={}, firstBad=[];
for(let m=1;m<=9;m++){
 const P=2**m, Q=new Map(),H=new Map();
 for(let x=1;x<n;x++){
  let u=x,v=x;for(let i=0;i<P;i++)u=F(u);v=u;for(let i=0;i<P;i++)v=F(v);
  const low=(y)=>y?31-Math.clz32(y&-y):32;
  const k=low(x^u), l=low(x^v);if(k>=30)continue;
  const z=x%(2**k), key=k+":"+z, val=Math.min(l-k,3);
  if(Q.has(key)&&Q.get(key)!==val)throw Error([m,x,k,l,Q.get(key)]);
  Q.set(key,val);
  if(H.has(key)&&H.get(key)[1]!==l&&Math.min(l,H.get(key)[1])<=k+3&&firstBad.every(y=>y[0]!==m))
   firstBad.push([m,H.get(key)[0],H.get(key)[1],x,l,k,z]);
  H.set(key,[x,l]);hist[m]=(hist[m]??0)+1;
 }
}
if(!firstBad.some(v=>v.join(",")==="5,7,15,519,12,9,7"))throw Error("sharp failure");
console.log({hist,firstBad});
```

A separate exact attempt stores a dyadic time word as a canonical binary DAG. The OR of the preceding two columns is computed on aligned periods by memoized pairs of chunks. Integrating prefix parity inside a concatenation flips the right integrated chunk exactly when the left forcing word has odd parity. At the full period, odd forcing parity means attach the complement of the first half and double. This avoids enumerating every tick but the current memo table still grows steeply: on the single seed it already has 441,770 canonical nodes at bit 49 (period 2^20), and the next extension past the configured cap stops the replay. It is a representation, not a practical completion of the large right-rim scan. In particular it does not decide the next pivot after 104 or assert a tournament connectivity advance.

```js

const L=[-1,-1],R=[-1,-1],D=[0,0],P=[0,1],memo=new Map(), no=[1,0], pre0=[0,0];
function node(l,r){const k=l+","+r;if(memo.has(k))return memo.get(k);
 const i=L.length;memo.set(k,i);L.push(l);R.push(r);D.push(D[l]+1);P.push(P[l]^P[r]);return i;}
function flip(a){if(no[a]!==undefined)return no[a];const b=node(flip(L[a]),flip(R[a]));no[a]=b;no[b]=a;return b;}
let ops=0;
function OR(a,b,C){if(a===b)return a;if(a>b)[a,b]=[b,a];if(D[a]===0)return a|b;
 const k=a+","+b;if(C.has(k))return C.get(k);
 const z=node(OR(L[a],L[b],C),OR(R[a],R[b],C));C.set(k,z);ops++;return z;}
function prefix(a){if(pre0[a]!==undefined)return pre0[a];const l=prefix(L[a]),r=prefix(R[a]);
 return pre0[a]=node(l,P[L[a]]?flip(r):r);}
function raise(a,m){while(D[a]<m)a=node(a,a);return a;}
function next(a,b,seed){
 const m=Math.max(D[a],D[b]), c=OR(raise(a,m),raise(b,m),new Map()), q=seed?flip(prefix(c)):prefix(c);
 let u=P[c]?node(q,flip(q)):q;while(D[u]&&L[u]===R[u])u=L[u];return u;
}
const piv=[0];let a=0,b=1;
for(let i=1;i<=90;i++){
 const u=next(a,b,0);
 if(D[u]>D[b]&&!piv[D[u]])piv[D[u]]=i;
 if(i%4===0||D[u]>D[b])console.log([i,D[u],L.length,ops]);
 a=b;b=u;
 if(L.length>500000)break;
}
console.log(piv);

```
