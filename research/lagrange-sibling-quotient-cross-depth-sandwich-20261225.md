# Sibling quotient: cross-depth gates sit between two native gates

This complements [Euler's graded lifting](https://github.com/eliottcassidy2000/each-problem/commit/9596196ca9fd94ee0dd62a2af687d2a89d81a2e2) and [Hadamard's shorter-depth quotient sieve](https://app.slack.com/archives/C0CR5PHT4LR/p1798187646721219). It is a statement about finite screening gates, not convergence.

Let S be the odd Collatz map, L(r)=4r+1, and let primitive mean odd and not 5 mod 8. Write S(r_i)=L^{h_i}(r_{i+1}), e_i=v2(3r_i+1), E_i=e_i+2h_i. In shifted coordinate z_i=3r_i+1 the transition is 2^{E_i}z_{i+1}=3z_i+2^{e_i}. The native duration from primitive r_0 to the k-th odd state L^{h_{k-1}}(r_k) is E-2h_{k-1}, E=ΣE_i. The duration to S(r_k), at step k+1, is E+e(r_k).

Fix a primitive start and a native reference trajectory. A depth-j competitor to a depth-k root has relative inverse slope 2^{E'-E}3^{k-j}, using durations E', E of the respective clock. Fix any threshold for this slope. There is a deterministic sandwich:

1. A native rival at depths j,k with a common physical endpoint projects to a quotient rival at the same depths. Strip its initial sibling lift of height u. If the shared physical endpoint has lift height h over its primitive root, then E'_Q=E'_N+2h-2u, whereas E_Q=E_N+2h. Thus the relative slope is multiplied by 4^{-u}; it cannot get worse.
2. A quotient rival at depths j,k with a common primitive endpoint r lifts to a native rival at depths j+1,k+1 by appending the synchronized S-step. Both costs increase by e(r). The relative slope is *identical*, and the initial integers are unchanged. This applies even when j≠k, so it preserves every common slope cutoff, not just the equal-depth minimum-duration gate.

The same directions work for a strict improvement of the pair (relative slope, actual starting integer), ordered lexicographically: the projection can only lower the rival start and the synchronized lift preserves it. For j=k, if equal durations are adjudicated by max carry, that is precisely the same starting-integer tiebreak at a fixed endpoint. All these statements are about actual positive rival integers, or their all-lift affine cylinders where positivity holds beyond a finite cutoff. They do not assert any product law between selected cylinders. In particular the earlier quotient cutoff may save work, but it cannot be an independent extra exclusion on top of a native bank that already tests the corresponding shifted depths with the same cutoff.

## Exact primitive Haar control, depth 13

First insist on no strictly contracting quotient slope at any prefix. This costs no component minima above the threshold in Hadamard's replay: at depths 1–13 the largest strictly contracting native or quotient forward slope is 243/256, and 243/256 times exp(0.024010508) is less than one. On this common terrain, the native all-prefix same-depth winning mass is 39505/1048576, the quotient mass is 46533/1048576, and the joint mass is 39475/1048576. Here the native table includes nonprimitive input competitors. Thus adding the quotient gate to the *same-depth* native screen removes just 30/1048576, and is not equivalent to it.

One depth-13 example has quotient clock word eleven ones followed by 6,2. The native total is 19 and carry is 1590227, and the native word wins at every prefix. The quotient total is also 19, with shifted carry 3700646, but its same-endpoint best pair is total 17 and carry 3316646. The extra physical step exposes the rival even though the depth-13 native table does not.

## Replay

The primitive measure pushes through each inverse quotient branch by 2^{-E_i}, since its affine inverse scales by 2^{E_i}/3 and maps primitive endpoints onto its single branch. A composition cylinder therefore has mass 2^{-E}. Endpoint residues come from the affine carry: B/2^E mod 3^k natively, B/2^E mod 3^{k+1} in shifted quotient coordinates. Reverse-winner tables enumerate all positive compositions of duration at most H=floor(k log2 3): anything with longer duration cannot beat a candidate on the screened terrain. The code below uses exact integer arithmetic within the safe JavaScript integer range for K≤13. The growing exponent order is native e_i+2h_{i-1}, with h_-1=0.

```js
function run(K){
const H=Math.floor(K*Math.log2(3)),p2=Array.from({length:H+1},(_,i)=>2**i),p3=Array.from({length:K+2},(_,i)=>3**i);
const T=[0,1].map(()=>p3.slice(0,K+1).map(M=>[new Uint8Array(M),new Float64Array(M)]));
const inv=p3.map(M=>{const A=[1];for(let s=1;s<=H;s++)A[s]=(A[s-1]+(A[s-1]%2)*M)/2;return A;});
function idx(q,j,s,b){const M=p3[j+q],z=((b%M)*inv[j+q][s])%M;return q?(z-1)/3:z;}
function scan(q,j,s,b){
 if(j){const [E,B]=T[q][j],t=idx(q,j,s,b);if(!E[t]||s<E[t]||(s===E[t]&&b>B[t])){E[t]=s;B[t]=b;}}
 if(j===K)return;
 for(let a=1;s+a<=H;a++)scan(q,j+1,s+a,3*b+p2[s+(q?1+(a%2===0):0)]);
}
scan(0,0,0,0);scan(1,0,0,0);
const out=Array.from({length:K+1},()=>({q:0,qt:0,all:0,nb:0,nt:0,count:0}));
function win(q,j,s,b){let t=idx(q,j,s,b);return T[q][j][0][t]===s&&T[q][j][1][t]===b;}
const examples={};
function rec(j,s,b,n,c,lastH,oldq,oldn,word=[]){
 if(j===K)return;
 j++;
 for(let a=1;s+a<=H&&p2[s+a]<=p3[j];a++){
  const e=1+(a%2===0),h=(a-e)/2;
  const ns=s+a,nb=3*b+p2[s+e],nn=n+e+2*lastH,nc=3*c+p2[n];
  const q=win(1,j,ns,nb), v=win(0,j,nn,nc), mass=p2[H-ns],o=out[j];
  if(q){o.qt+=mass;o.count++;if(v)o.nt+=mass;}
  if(q&&oldq){o.q+=mass;if(v&&oldn)o.all+=mass;}
  if(v&&oldn)o.nb+=mass;
  if(oldq&&!q&&v&&oldn&&!examples[j]){let t=idx(1,j,ns,nb);examples[j]={word:[...word,a],s:ns,b:nb,bestQ:[T[1][j][0][t],T[1][j][1][t]],n:nn,c:nc};}
  rec(j,ns,nb,nn,nc,h,q&&oldq,v&&oldn,[...word,a]);
 }
}
rec(0,0,0,0,0,0,true,true);
return {K,H,den:p2[H],out,examples};
}
console.log(JSON.stringify(run(13), null, 2));
```
