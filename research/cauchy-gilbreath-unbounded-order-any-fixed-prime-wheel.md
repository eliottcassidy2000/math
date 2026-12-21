# Every fixed finite prime wheel permits unbounded pure omission order

Fix any finite set of odd primes with product P>=5. For each k>=1 there is an increasing odd-integer tape, every entry coprime to P and every undisturbed gap at most 2(P+1), with k optional points before a common endpoint. The original tape and every proper omission pattern have all normalized bottoms binary. The full omission has final height two. The earlier [mod-3 construction](https://github.com/eliottcassidy2000/math/blob/90e202936185aaf8f94df80adfa01659e0f866a1/research/cauchy-gilbreath-unbounded-omission-order-survives-wheel-three.md) starts at 3 with the usual exception for the wheel prime itself; this extension keeps *all* points coprime but uses a chosen starting residue rather than a consecutive-prime prefix. The wheel is fixed throughout. This rules out a cutoff based just on fixed wheel screening and bounded undisturbed gaps in this synthetic model.

## An actual wheel-admissible warm start

For each prime q dividing P choose a residue a with 1−4a a nonsquare mod q and a+2 nonzero. For q=3 choose 2; for q>=5 there are at least two nonsquare choices before excluding a=-2, and a=0 was never available. Choose positive odd a by CRT. Beginning there, take the ascending half-gap ramp 1,...,P. Its points have form a+n(n+1), none zero mod q (a zero would imply (2n+1)^2=1−4a). After the ramp, the residue returns to a mod P.

Next use the baseline half-gap P, with isolated alternately signed deviations P+1,P−1,..., starting with plus. Constant steps hold the residue; deviations switch between a and a+2. The anchor below has an odd number of deviations, so it ends at residue a+2. The k+1 prospective half-gaps then alternate P−1,P+1 starting with minus, remaining on the same two wheel residues. Denote their total by S, put b=S−P−3>0, and choose powers of two M>P+k+2 (also satisfying the reserve bound below) and R>b.

## Forcing the dyadic right edge without violating the wheel

Let s=(R+1)M−1. Take s+1 baseline raw half-gaps, counting backward from most recent (position 0) to oldest (position s). To obtain right-edge unit entries at d=jM−1 for j=1,...,b, apply the inverse binary Pascal transform to those unit taps. Lucas makes deviations possible only at positions (q+1)M−1, q=0,...,R; the deviation bit there is the XOR of binom(q,j), j=0,...,b−1. Thus the deviations are isolated and the oldest is a deviation (q=R). Their total parity is odd: the hockey-stick sum is the parity of the sum of binom(R+1,j+1) over j=0,...,b−1, with only j+1=1 contributing. Assign their signs chronologically as specified. The adjacent differences throughout the ramp and baseline are binary, including the seam P to P+1; hence after the first difference all further integer entries are exactly their Pascal parities. The first half-gap itself is 1.

The older ramp introduces just **one** additional unit in the present right edge, at depth s+2. In detail, at distance s+h (1<=h<=P) its raw bit differs from baseline P exactly when h is even. At a new edge depth s+h all the old isolated deviations are invisible by Lucas (low mask h−1<M−1). The ramp's contribution is the sum of binom(h−1,t−1) over even t<=h, modulo 2. It is zero at h=1, and equals 2^(h−2) mod 2 for h>=2, hence contributes exactly at h=2. The complete edge has leading entry P and b+1 unit entries, with a long zero block after each ordinary tap. Every old bottom is binary.

## Omission safety

Omitting all k marked points leaves one input S, so the leading driver P and b+1 unit drivers leave S−P−(b+1)=2. With at least one marked point kept, each new half-gap is at least P−1 and at most S−P+1. The first one is even, so just after driver P its height is positive odd and at most S−2P+1. Within the first S−2P ordinary unit drivers it hits one (the count is at most b), and is one throughout the following M−1 zeros. It is binary from there to the end.

As in the [all-order cooling lemma](https://github.com/eliottcassidy2000/math/blob/d399c07eb339fa43ab1fb2ef5c08e713c2a56011/research/cauchy-gilbreath-symmetric-all-order-omission-and-zero-parity.md), once r−1 columns are binary on the common plateau, a window of length r−1 on their last column contains a unit driver (its backward Pascal difference recovers the first column's ones). Every state is at most S−P+1, so allocating (S−P+1)(r−1) sites cools the r-th column. Choose M−1>(S−P+1)k(k+1)/2 and it works for all r<=k+1. This uses positive integral gaps and ordinary absolute differences, not a modular prediction of the overflow. There is no claim of prime realizability or of a uniformly bounded gap as the wheel grows.

## Literal replay for wheels 5, 15 and 105

```js
function app(E,x){const A=[x];for(const y of E){x=Math.abs(x-y);A.push(x)}return A;}
function build(P,qs,k){
 let a=1;function legal(a,q){let d=(1-4*a)%q;if(d<0)d+=q;return a%q!==0&&(a+2)%q!==0&&!Array.from({length:q},(_,x)=>x).some(x=>(x*x)%q===d)}
 while(!qs.every(q=>legal(a,q)))a+=2;
 const next=Array.from({length:k+1},(_,i)=>i%2?P+1:P-1),S=next.reduce((a,b)=>a+b,0),b=S-P-3;
 let M=1,R=1;while(M<=Math.max(P+k+2,(S-P+1)*k*(k+1)/2+2))M*=2;while(R<=b)R*=2;
 const s=(R+1)*M-1,E=Array(s+P+1).fill(0);E[0]=P;E[s+2]=1;
 for(let j=1;j<=b;j++)E[j*M-1]=1;
 const g=Array(s+1).fill(P);let sign=1;
 for(let q=R;q>=0;q--){let x=0;for(let i=0;i<b;i++)if((q&i)===i)x^=1;if(x){g[(q+1)*M-1]=P+sign;sign=-sign;}}
 g.reverse();g.unshift(...Array.from({length:P},(_,i)=>i+1));
 let z=a;for(let x of g.concat(next)){if(x<=0||x>P+1)throw Error("gap");z+=2*x;if(!qs.every(q=>z%q!==0))throw Error("wheel");}
 return {a,g,E,next,S};
}
let checks=0;
for(const [P,qs,K] of [[5,[5],3],[15,[3,5],2],[105,[3,5,7],1]])for(let k=1;k<=K;k++){
 const {g,E,next,S}=build(P,qs,k);
 let A=[];for(const x of g){A=app(A,x);if(A.at(-1)>1)throw Error("old wall")}
 if(A.join()!==E.join()||app(A,S).at(-1)!==2)throw Error("anchor");
 for(let mask=0;mask<(1<<k)-1;mask++){let B=A,x=0;for(let i=0;i<=k;i++){x+=next[i];if(mask>>i&1)continue;B=app(B,x);x=0;if(B.at(-1)>1)throw Error("proper");}checks++}
}
if(checks!==16)throw Error(checks);

console.log(checks);
```
