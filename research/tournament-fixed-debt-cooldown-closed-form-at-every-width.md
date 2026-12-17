# Exact cooldown after one imbalanced append-only burst

The [online water-filling theorem](https://github.com/eliottcassidy2000/math/blob/1196312c79bd3073fa41ee1f08f6c08397b6c59b/research/ramanujan-append-only-tournament-online-score-water-filling.md) optimizes arbitrary named score histories. When named scores stop changing after one burst, the optimum has a closed form independent of how later pairs are grouped.

Let the burst create s₀ auxiliary pairs carrying fixed total debt D≥0. At its balanced first optimum the 2s₀ debt magnitudes are b or b+1, with D=2s₀b+h and 0≤h<2s₀. Thereafter let R be the cumulative number of additional pairs, holding named centered scores fixed. The best auxiliary vector is:

- For R≤b−s₀, each original magnitude decreases by R and every one of the 2R newcomers has magnitude s₀. The square sum is (2s₀−h)(b−R)²+h(b+1−R)²+2R s₀².
- Otherwise all 2(s₀+R) magnitudes are balanced as integers allow. With n=2(s₀+R), q=⌊D/n⌋ and H=D−nq, the sum is nq²+(2q+1)H.

Half this cost is the auxiliary triangle deficit. Negating all centered scores handles the opposite sign.

## Proof

The append-only width bound forces each original magnitude u to remain at least u−R. In the early range both lower bounds are at least s₀. Taking them at equality and balancing all newcomers at s₀ is exactly the static clipped-level minimum. Early checkpoints compose because originals move by the incremental pair count and previous newcomers stay put. In the late range the static lower bound is the completely balanced vector; the only issue is whether its coordinates can be reached along the actual history.

Write q_real(R)=D/[2(s₀+R)]. If b<s₀, that level is already ≤s₀ at R=0 and there is no early phase. Otherwise let r₀=b−s₀+1. At the first late date s₀−1<q_real(r₀)<s₀. There are h+2(b+1−s₀)≥h ceiling slots, enough for the originally higher magnitudes whose lower bound is still s₀. In the late range the real free level decreases at rate at most one per added pair, so its gap above the largest original lower bound b+1−R is nondecreasing. While that lower bound still requires a ceiling slot, the floor is b−R. Over one additional pair in that interval the ceiling-slot count changes by n_old−2q_new≥0. Thus those h originals can still be assigned after any jump from the early range. Older newcomers that were at s₀ may also fall to the late level: q_real(r₀)>s₀−1 and the subsequent decline is at most one per pair. No target exceeds s₀, so none of the early coordinates requires an increase in that jump.

Between two late dates s pairs apart, the floors decrease by at most s. If by strictly less than s, any assignment of the old coordinates respecting their number is within the width. If by exactly s, all previously high coordinates must receive high slots, and the difference in available high counts is s(n_old−2q_new)≥0. Hence the assignment is always possible. The [exact imbalanced extension](https://github.com/eliottcassidy2000/math/blob/80fd6425c0d808eb625e9caafd5abbac3fc44ab4/research/weil-grh-append-only-imbalanced-score-width-deficit.md) realizes the old score changes and the balanced new pair groups with no old arc reversed. This proves attainment simultaneously at all checkpoints.

The nine-unit burst at width one gives 41,27,17,11,9 then stays at 9. At width three with debt 30 the cost is 150,114,90,78,66,58,54,50,46,42,38,34,30 and then remains 30. Newly born slots carry exactly the *original pair width* in the early phase, which is why the initial delay is not recovered by independently minimizing the deficit at each order.

The [Ferrers score-envelope proof](https://github.com/eliottcassidy2000/math/blob/339ccb2222e54824a55d2804e7744a6400b6da74/research/tournament-append-only-ferrers-majorization-score-envelope.md) compares allowed newcomer profiles, whereas the [nested all-moduli board](https://github.com/eliottcassidy2000/math/blob/ca612d2377866c75862ab05c0c2a400aa1936c10/research/gauss-nested-all-moduli-triangle-deficit-log-average.md) needs a legal history, and the [sparse-height criterion](https://github.com/eliottcassidy2000/math/blob/34507b5ab5c4fe3db40aad945b89a0c12566bdb4/research/dedekind-grh-power-sparse-tournament-boards-by-positive-divided-differences.md) thins the observation times without optimizing arc space. This formula prices the encoding cooldown; it supplies no prime-cancellation estimate.

## Replay

The closed profile agrees with ordinary box water filling at 156,384 checkpoints under mixed-width schedules.

```js
function closed(S,D,R){
 const b=Math.floor(D/(2*S)),h=D%(2*S);
 let old=Array.from({length:2*S},(_,i)=>b+ +(i<h)),n=2*(S+R);
 if(R<=b-S)return old.map(x=>x-R).concat(Array(2*R).fill(S)).sort((a,b)=>a-b);
 const q=Math.floor(D/n),r=D%n;
 return Array.from({length:n},(_,i)=>q+ +(i<r)).sort((a,b)=>a-b);
}
function greedy(a,D,s){
 const lo=a.map(x=>x-s), hi=a.map(x=>x+s), count=2*s;
 const at=k=>a.map((x,i)=>Math.min(hi[i],Math.max(lo[i],k))).concat(Array(count).fill(k));
 const sum=x=>x.reduce((a,b)=>a+b,0);
 let a0=-D-100,b=D+100;
 while(a0+1<b){let m=(a0+b)>>1;if(sum(at(m))<=D)a0=m;else b=m;}
 const L=at(a0),U=at(a0+1);let h=D-sum(L);
 for(let i=0;i<L.length&&h;i++)if(U[i]>L[i]){L[i]++;h--;}
 if(h!==0)throw Error("invariant");
 return L.sort((a,b)=>a-b);
}
let c=0;
for(let S=1;S<=12;S++)for(let D=0;D<=180;D++)for(let a=0;a<12;a++){
 let z=closed(S,D,0),R=0;
 for(const s of [a+1,1,(a%3)+1,1,3,2]){
   z=greedy(z,D,s);R+=s;if(String(z)!==String(closed(S,D,R)))throw [S,D,R,z,closed(S,D,R)];c++;
 }
}
console.log(c);
```
