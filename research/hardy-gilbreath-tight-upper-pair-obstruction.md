# Gilbreath carry: tight upper bounds do have joint obstructions

The [69-cut window theorem](https://github.com/eliottcassidy2000/math/blob/74a8ec77288be633dcfe2f570503c8278637f462/research/gilbreath-unique-endpoint-pivot-and-arbitrary-suffix-banks.md) uses upper bounds fixed at the true endpoint. If instead we choose each bound as tight as possible while still admitting an individual bad tape, those reads are not jointly realizable, even for the same fixed incoming shallow state and carry.

Use the recorded 8192-gap cap-36 five-row panel, fix the true prefix through 44, require a bad tape and an exact endpoint at the pivot 1985. All values below are in half-gap sums.

| Cut | True sum | Minimum over full bad tapes |
|---:|---:|---:|
| 1995 | 8687 | 8847 |
| 1997 | 8692 | 8876 |

Each minimum is attained individually by a tape with a complete suffix. The two corresponding upper bounds together are impossible: the forward frontier is empty already at cut 1997. Raising either bound by 8, while holding the other fixed, restores a full witness. Eight is sharp since the measured source residues fix each endpoint sum modulo 8. The common cheaper start at 1985 translates all suffix sums down by 8, so the same incompatibility and repairs hold in that branch if both bounds are translated. This is not a counterexample to the true-threshold window theorem.

More globally, for the exact pivot, a single tape hits the pointwise minimum at *every* cut from q to 8192 exactly when q >= 7078 (for q>1985). Starting at 7077 first fails at 7079. The minima at 7077 and 7078 are 96 and 88 below their true sums. Feasibility of a complete suffix envelope is monotone in its starting cut, so checking 7077 and 7078 is sufficient for this boundary. These are finite statements about the measured panel, not a result for all prime gaps.

## Verification

Use the pinned source linked above, delete the final block starting with `const cache=new Map();`, and append this inside the same script. The first forward pass retains a minimum for each six-slot state and the reverse pass drops states without a full suffix. The second forward pass keeps the least cost at each surviving state after each requested threshold, which is exact since two histories at the same state allow identical future transitions. It checks full existence rather than assuming pointwise realizability.

~~~js
function sharpBoundsReplay() {

const seed=earlyBits(44).P;
const M=1985;
let P=new Map(seed);
for(let n=cut+1;n<=M;n++){
 const Q=new Map(),u0=(actual[n-1]&7)||8;
 for(const [a,v] of P)arcs(a,n,(b,u)=>{const z=(v<<BigInt((u-u0)/8))&(n===M?(bits[n]<<1n)-1n:mask);if(z)Q.set(b,(Q.get(b)??0n)|z);});
 P=Q;
}
if(P.size!==1||[...P.values()][0]!==(bits[M]|(bits[M]>>1n)))throw Error("unexpected carry at pivot");
const init=[...P.keys()][0];
let X=new Map([[init,pref[M]]]);
const F=[],mm=[];
for(let n=M;n<=N;n++){
 F[n]=[Float64Array.from(X.keys()),Int32Array.from(X.values())]; if(n===N)break;
 const Y=new Map();for(const [s,c] of X)arcs(s,n+1,(b,u)=>{if(c+u<(Y.get(b)??Infinity))Y.set(b,c+u);});X=Y;
}
let live=new Set(X.keys());
for(let n=N;n>M;n--){
 const [K,V]=F[n];let low=Infinity;for(let i=0;i<K.length;i++)if(live.has(K[i]))low=Math.min(low,V[i]);
 mm[n]=low-pref[n];let before=new Set();
 for(const s of F[n-1][0])arcs(s,n,b=>{if(live.has(b))before.add(s);});live=before;
}
function test(filter,start=M+1,end=N){
 let Y=new Map([[init,pref[M]]]);
 for(let n=M+1;n<=end;n++){
 const Z=new Map();for(const [s,c] of Y)arcs(s,n,(b,u)=>{if(n>=start&&filter(n)&&c+u>pref[n]+mm[n])return;if(c+u<(Z.get(b)??Infinity))Z.set(b,c+u);});
 Y=Z;if(!Y.size)return n;
 }
 return 0;
}

let lo=M+1,hi=N;while(lo<hi){const mid=(lo+hi)>>1;if(test(()=>true,mid))lo=mid+1;else hi=mid;}
function couple(i,j,allowi=0,allowj=0){
 let Y=new Map([[init,pref[M]]]);
 for(let n=M+1;n<=i;n++){
 const Z=new Map();for(const [s,c] of Y)arcs(s,n,(b,u)=>{if(c+u<(Z.get(b)??Infinity))Z.set(b,c+u);});Y=Z;
 }
 Y=new Map([...Y].filter(([s,c])=>c<=pref[i]+mm[i]+allowi));
 for(let n=i+1;n<=N;n++){
 const Z=new Map();for(const [s,c] of Y)arcs(s,n,(b,u)=>{if(n===j&&c+u>pref[n]+mm[n]+allowj)return;if(c+u<(Z.get(b)??Infinity))Z.set(b,c+u);});
 Y=Z;if(!Y.size)return n;
 }
 return 0;
}
return {lo,lastFail:test(()=>true,lo-1),pair:[mm[1995],mm[1997]],minTest:[couple(1995,1997),couple(1995,1997,8,0),couple(1995,1997,0,8)],
earlyReference:[pref[1995],pref[1997]],lastExcess:[mm[lo-1],mm[lo]],rightCheck:test(()=>true,lo)};

}
const got = sharpBoundsReplay();
const wanted = {"lo":7078,"lastFail":7079,"pair":[160,184],"minTest":[1997,0,0],"earlyReference":[8687,8692],"lastExcess":[-96,-88],"rightCheck":0};
if (JSON.stringify(got)!==JSON.stringify(wanted)) throw Error(JSON.stringify(got));
console.log(got);
~~~
