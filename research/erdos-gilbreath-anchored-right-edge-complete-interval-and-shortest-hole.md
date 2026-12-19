# The anchored prime-2 wall has an exact append interval certificate

**PROVED right-edge reduction; FINITE-EXACT prime sweep.** Start at the actual prime 3 and use the ordinary consecutive half-gaps (next prime minus current prime)/2. For a finite prefix, write B=(b₀,…,b_(k−1)) for its right edge, ordered from top toward apex. A candidate new half-gap h makes the new right edge by c₀=h and c_(i+1)=|c_i−b_i|. If all earlier prime-2 wall values have been 1, the next wall value stays 1 exactly when the new half-gap apex c_k belongs to {0,1}: the adjacent update is |1−2c_k|. Thus the right-edge operation is genuinely anchored, not a test of an arbitrary translated cone.

Set M=1+Σ b_i. The safe set of integer h≥0 has maximum M. Its exact interval criterion and largest-hole certificate are:
* Read B backwards with K=1. As long as b_i≤K, replace K by K+b_i. If no test fails, the safe set is precisely [0,M] in integers.
* At the first failure b_i>K, stop. The largest unsafe h≤M is exactly **M−2K−1**. In particular the final safe interval is [M−2K,M]. The missing part may include more than one hole, and a hole at 0 alone is harmless for positive gaps.

Proof: the backward preimage of [0,K] under |x−b| on the nonnegative integers is [max(0,b−K),b+K]. The first failed comparison therefore leaves its largest hole at b−K−1, exactly 2K+1 below the new maximum. Every subsequent backward reflection with center a adds a to the maximum and to the largest hole: the upper inverse branch carries the hole to a+h, and any additional holes on the lower branch are at most a. This also proves necessity in the complete case. Beyond M all folds are subtractive and the apex is h−Σ b_i.

The [cap-two temporal obstruction](https://github.com/eliottcassidy2000/abstract-structures/blob/bdb39f2722dbb1cbb2bb169cc5d3401c3d38d700/abstract-concepts/gilbreath-cap-two-alternating-pulse-interval-gate.md) talks about successive heights *in one fixed column*. The present certificate instead runs up a moving right edge and tests the entire possible append interval at once. In particular it identifies a concrete sufficient prime theorem: preserve the backwards inequalities on every consecutive prime prefix and bound the next half-gap by 1+Σ b_i. Neither is proved beyond the finite range.

## Prime and prime-subsequence branches separate

Through primes ≤300,000, every checked actual prime-2 append has the complete-interval certificate, and the actual half-gap is inside it. In fact every smaller nonnegative half-gap would also keep that next apex cold. No translated admissibility or conjectural prime model is used in this finite statement.

Mere primality of all listed endpoints does not preserve the certificate. Among **all strictly increasing prime subsequences starting at 3 whose successive appended apices stay binary**, the shortest prefix with a positive interior hole has five half-gaps and is unique at that length:
```
3, 5, 7, 11, 19, 29
half-gaps 1,1,2,4,5; right edge 5,1,1,0,0
```
The last safe interval is [2,8], and appending 31 (an actual prime and the immediate successor of 29) is the hole h=1: the half-gap apex is 2 and the wall would be 3. The prefix has skipped 13,17,23. Thus even a correct local next-prime step can fail after an earlier nonconsecutive history. Loss of the full interval at h=0 can occur earlier and is not counted as the positive-hole obstruction.

## Replay

The finite scan uses an Eratosthenes sieve and O(P²) edge updates, P the number of primes in range. The shortest-subsequence scan has no arbitrary upper cutoff on endpoint or gap: M is an exact universal upper bound on a safe append at each node. The numbers of cold prime subsequences after depths 1–5 are 1,1,1,3,8. Copy into Node.js.

```js
function prime(n){if(n<2)return false;for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true;}
function edge(B,h){const C=[h];for(const b of B)C.push(Math.abs(C.at(-1)-b));return C;}
const width=B=>1+B.reduce((s,x)=>s+x,0);
function shield(B){let K=1;for(let i=B.length-1;i>=0;i--){if(B[i]>K)return [i,K,width(B)-2*K-1];K+=B[i];}return [-1,K,-1];}
function shortest(){
 let Q=[[[3],[]]],summary=[],hits=[];
 for(let k=1;k<=5;k++){
  let R=[];for(const [A,B] of Q)for(let h=1;h<=width(B);h++){
   const p=A.at(-1)+2*h;if(!prime(p))continue;
   const C=edge(B,h);if(C.at(-1)>1)continue;
   const [j,K,z]=shield(C),S=[...A,p];R.push([S,C]);if(z>=1)hits.push([k,S,C,z,prime(p+2*z)]);
  }
  summary.push(R.length);Q=R;
 }
 return {summary,hits};
}
function run(X){
 const P=Uint8Array.from({length:X+1},(_,i)=>i>1?1:0);
 for(let i=2;i*i<=X;i++)if(P[i])for(let j=i*i;j<=X;j+=i)P[j]=0;
 const ps=[];for(let i=2;i<=X;i++)if(P[i])ps.push(i);
 const b=new Uint16Array(ps.length),bad=[],shield=new Map();let fails=0,minEx=Infinity,first=null;
 for(let k=1;k<ps.length-1;k++){
  const g=(ps[k+1]-ps[k])/2;let K=1,j=k-2;
  for(;j>=0;j--){if(b[j]>K)break;K+=b[j];}
  if(j>=0){fails++;if(bad.length<15)bad.push([ps[k],g,j,b[j],K,Array.from(b.slice(0,k-1))]);}
  else if(K-g<minEx){minEx=K-g;shield.set(ps[k],[K,g]);}
  let a=g,L=0,U=g;for(let i=0;i<k-1;i++){const t=Math.abs(a-b[i]),z=b[i];b[i]=a;a=t;
    const a0=Math.abs(L-z),a1=Math.abs(U-z);if(L<=z&&z<=U)L=0;else L=Math.min(a0,a1);U=Math.max(a0,a1);}
  b[k-1]=a;if(a>1)throw Error("anchor");
  if(U>1&&!first)first=[ps[k],ps[k+1],g,L,U];
 }
 return {fails,bad,shield:[...shield],first,primes:ps.length};}
const R=shortest();if(R.summary.join()!=="1,1,1,3,8"||JSON.stringify(R.hits)!=="[[5,[3,5,7,11,19,29],[5,1,1,0,0],1,true]]"||edge(R.hits[0][2],1).at(-1)!==2)throw Error("positive hole");
const S=run(300000);if(S.fails||S.first||S.shield[0][1][0]!==1||S.shield.length!==1)throw Error("actual prime sweep");
console.log(R,S.primes,S.shield);

```
