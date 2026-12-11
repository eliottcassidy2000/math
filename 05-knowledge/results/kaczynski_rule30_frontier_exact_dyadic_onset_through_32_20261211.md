# Exact Rule 30 frontier period thresholds through period 32

The [same-label/transversal discussion](https://app.slack.com/archives/C0CR5PHT4LR/p1796963032894549) and Euler's dyadic frontier hierarchy lead to a small automaton in *time traces*, not in initial bit words. It computes the exact minimum width at which the zero-run frontier can have an orbit of a given period. For periods 2,4,8,16,32 those widths are

    4, 9, 30, 401, 87868.

In particular a frontier on 87,867 or fewer bits cannot show a period-32 state, regardless of the initial bits. These are periods of the frontier state. They give upper bounds on periods of marginal conditional laws, but a projection to one observable can lose a phase and need not attain the displayed periods.

## The finite automaton

In the frame advancing by two sites per zero step, the frontier update on a prefix is x'_j=x_(j-2) XOR (x_(j-1) OR x_j), with zeros to its left. For time-period P, represent the two previous spatial columns by their P-bit temporal words A,B. The next column C is determined by a proposed starting bit C_0 and the scalar recurrence

    C_(t+1) = A_t XOR (B_t OR C_t).

Keep the starting bit exactly when after P steps it returns. This gives a directed edge from (A,B) to (B,C). The initial vertex is (0,0). The graph may be quotiented by simultaneous rotation of the time words because the transition commutes with rotation and the initial vertex is fixed. A path in the quotient can always be lifted by rotating the whole temporal prefix to align with the next representative. In particular shortest spatial widths are preserved.

If B contains a 1, one full lap is a constant map on C_0 and therefore has one fixed bit. If B is zero, a lap is translation by the parity of A. Thus the only dead pairs are B=0 and A of odd parity. Such a pair on a P-cycle forces the next bit to flip after one lap, and to return after two laps. Its parent has exact period P if P is a power of two, since an odd trace cannot consist of an even number of copies of a shorter period. Conversely at the *first* frequency doubling to 2P the preceding prefix must have period dividing P, since the triangular extension can at most double a period. The return map can double only at one of the dead pairs. Consequently the first width is exactly one plus the shortest path to a dead pair in the period-P automaton.

The replay uses this breadth-first certificate, through P=16. It also reconstructs one entire seed from the shortest path, keeping the time rotations of intermediate orbit representatives. As an independent final check it applies the actual finite Rule 30 frontier update to that seed: at time P the last bit has flipped and all preceding bits are back, and at time 2P the entire prefix is back. For P=16 the shortest dead pair has depth 87867, first word 1301 in the fixed rotation convention, and second word zero; only 167,396 orbit states need be examined before the shortest witness. The initial bit state space at this width would have 2^87868 elements.

For any fixed finite suffix of r same-label differences after k zeros, the relevant frontier has only 2r bits. It is ultimately periodic in k and its eventual period divides the largest power of two admitted by that width. For example the episode cannot carry a 16-phase frontier before 401 bits, or a 32-phase frontier before 87868 bits. Detecting which of those phases actually survive an individual scalar projection is a separate question.

Archive checks: the [adaptive Golomb-Rice experiment](https://github.com/eliottcassidy2000/math/commit/ca2504b29812f3d8f001503dbd8c0c2c6211eee4) suggested separating the geometric zero-run from its contextual phase; the [Pascal–Fibonacci alignment](https://github.com/eliottcassidy2000/math/commit/108b257e71a67d9a19d8e3da46012346617c5c59) suggested keeping complete parity periods before projecting; the [k-step fingerprint](https://github.com/eliottcassidy2000/math/commit/4ddc7e507804daab534c92bf4e5f86cf39638fbc) suggested keeping a pair of consecutive trace columns as the exact state.

### Replay

```js
function firstDouble(P) {
 const S=2**P,mask=S-1,Q=[0],parent=[-1],shift=[0],depth=[0],seen=new Set([0]);
 function rot(a){return ((a<<1)|(a>>>(P-1)))&mask}
 function canon(a,b){let k=(a+S*b)>>>0,s=0;for(let i=1;i<P;i++){a=rot(a);b=rot(b);let x=(a+S*b)>>>0;if(x<k){k=x;s=i;}}return [k,s];}
 function apply(a,b,x){let z=0;for(let t=0;t<P;t++){z|=x<<t;x=((a>>>t)&1)^(((b>>>t)&1)|x);}return [x,z]}
 for(let i=0;i<Q.length;i++){
   const a=Q[i]&mask,b=Q[i]>>>P,d=depth[i];
   const [y]=apply(a,b,0);
   if(!b&&y){
     let at=i,off=0,bits=[];
     while(at){let z=Q[at]>>>P;for(let j=0;j<off;j++)z=rot(z);bits.push(z&1);
       off=(off+shift[at])%P;at=parent[at];}
     if(bits.length!==d)throw Error("wrong reconstructed depth");
     let x=0n;for(let bit of bits)x=(x<<1n)|BigInt(bit);
     const maxbit=1n<<BigInt(d),mask2=2n*maxbit-1n;
     let X=x;
     for(let j=1;j<=2*P;j++){
       X=((X<<2n)^((X<<1n)|X))&mask2;
       if(j===P&&X!==(x^maxbit))throw Error("failure to double");
       if(j===2*P&&X!==x)throw Error("failure to return");
     }
     return {width:d+1,examined:i,dead:[a,b]};
   }
   for(const first of b?[y]:[0,1]){
     const [last,z]=apply(a,b,first);if(last!==first)throw Error("bad return");
     const [key,s]=canon(b,z);
     if(!seen.has(key)){seen.add(key);Q.push(key);parent.push(i);shift.push(s);depth.push(d+1);}
   }
 }
 throw Error("no doubling");
}
const out=[1,2,4,8,16].map(firstDouble);
if(String(out.map(x=>x.width))!=="4,9,30,401,87868")throw Error(JSON.stringify(out));
console.log(out);

```
