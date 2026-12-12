# An exact Pascal covering radius for every width and irregular observation schedule

2026-12-12. Extends the [dyadic one-defect control calculation](https://github.com/eliottcassidy2000/math/commit/eccfab59678148c04230c24426845b93f5b2506e) and [Shannon's near-dyadic minimax formulas](https://github.com/eliottcassidy2000/math/commit/a3b170faed417037e8eddbadbbdb25b9eb972c14). This is a deterministic control theorem for a strip with one large initial defect and a binary suffix. It does not say the actual prime gaps are a controllable drive.

Let P be a power of two. The code C(P,k), 0<=k<=P, consists of the length-P evaluations over F2 of the first k binary digital monomials m_j(i)=1_{(i & j)=j}, j=0,...,k−1. Give position i an arbitrary nonnegative integer multiplicity n_i (zero punctures it, positive n_i repeats it). Write R_P(n,k) for the ordinary covering radius of this repeated code. There is an exact recurrence, with H=P/2:

    k=0:        R_P(n,k) = sum_i n_i.
    P=1,k=1:   R_1(n,1) = floor(n_0/2).
    0<k<=H:   R_P(n,k) = R_H((n_i+n_(i+H))_i,k).
    H<k<=P:   R_P(n,k) = sum_i floor(n_i/2)
                         + R_H(((n_i mod 2)(n_(i+H) mod 2))_i,k−H).

So the weighted-by-visits minimax can be calculated in O(P) arithmetic operations, and an attaining target reconstructed backward. Arbitrarily punctured, repeated, or unequally observed phases need no exponential syndrome search.

## Proof: the two signs on the diagonal seam

For a target word within the repeated observations, write a_i for its signed imbalance at phase i, number of zeros minus number of ones. Its allowed values are −n_i,−n_i+2,...,n_i. If N=sum n_i then its distance to the closest codeword is

    (N − max_(c in C) sum_i a_i (−1)^c_i)/2.

Thus minimize this signed maximum over the allowed imbalances to obtain the radius. If k<=H, the codeword has form (u,u), so imbalances add, with the exact permitted ranges for the merged multiplicities. If k>H, the codeword has form (u,u+v), where u is arbitrary and v∈C(H,k−H). For fixed v, maximize first over u to get the sum of |a_i+a_(i+H)(−1)^v_i|.

Now simultaneously replace each pair of magnitudes by the smallest magnitudes with their required parities, keeping the relative sign when both are odd. This never increases either of the two displayed absolute values. For two even magnitudes both can be set to zero; for mixed parities both absolute values are odd and can be reduced to 1; for two odd magnitudes the same-sign sum has size at least 2 and the opposite-sign difference is at least zero, both attained by unit magnitudes. Hence it is always optimal to make each repeated observation as balanced as its parity permits. A pair with at least one odd count contributes one fixed unit, with a free signed term (−1)^v_i exactly when both are odd. Translating the reduced signed maximum back to distances gives the formula: the additive floor terms are the removed balanced pairs. The decisions also reconstruct an attaining target by lifting each chosen sign or merged imbalance.

## All strip widths and times in logarithmically many operations

For the one-defect strip of width F=k+1, time T gives observations at t=0,...,T−1 modulo P, with P the least power of two >=k. The largest worst-case number of binary hits on the defect equals this covering radius (the exterior drive reaches each coset by the causal Pascal map). Let T=qP+s, 0<=s<P, and put A=(P−s) floor(q/2)+s floor((q+1)/2). The scalar radius is

    k=0: R(T,0)=T.
    k=P: R(T,k)=A.
    k<P: R(T,k)=A+R(T',k−P/2), where
         T'=max(0,s−P/2) if q is even,
         T'=max(0,P/2−s) if q is odd.

Indeed for even q the odd-count pairs occupy a prefix of the half, and for odd q they occupy a suffix. The latter is equivalent to a prefix by XOR with H−1: digital monomials transform triangularly under this translation because every submask of j has index <=j. Recompute P for the smaller k on each recursion. Thus evaluating the radius takes O(log k) integer divisions and additions. It is nondecreasing in T and increases by at most one per added observation, so exact minimum time to burn height M to binary is found by binary search for R(T,k)>=M−1. One can cap the search using R(2P,k)=P and repetition of that offset. For example width 12 and height 11 requires exactly 26 updates in the one-defect game, width 18 and height 11 takes 36, and width 37 and height 30 takes 93. These are statements about the worst binary initialization of the suffix, not about multiple initial high defects.

The recurrence was separately compared with exhaustive nearest-codeword distances in 665 randomized small punctured/repeated cases (P<=8, at most 15 observations), and its scalar form matched the vector recursion on 39,150 (T,k) pairs.

```js
const sum=a=>a.reduce((u,v)=>u+v,0);
function vector(a,k){
 const P=a.length;if(!k)return sum(a);if(P===1)return Math.floor(a[0]/2);
 const H=P/2;
 if(k<=H)return vector(a.slice(0,H).map((v,i)=>v+a[i+H]),k);
 return sum(a.map(x=>Math.floor(x/2)))+vector(a.slice(0,H).map((v,i)=>(v&a[i+H])&1),k-H);
}
function scalar(T,k){
 if(!k)return T;let P=1;while(P<k)P*=2;
 const q=Math.floor(T/P),s=T%P;
 const A=(P-s)*Math.floor(q/2)+s*Math.floor((q+1)/2);
 return k===P?A:A+scalar(q%2?Math.max(0,P/2-s):Math.max(0,s-P/2),k-P/2);
}
function brute(a,k){
 const rows=a.flatMap((v,i)=>Array(v).fill(i)),T=rows.length,C=[];
 for(let c=0;c<2**k;c++){
  let w=0;for(let i=0;i<T;i++){let b=0;for(let j=0;j<k;j++)
   if((c>>j&1)&&(j&rows[i])===j)b^=1;w+=b<<i;}
  C.push(w);
 }
 const pop=x=>{let z=0;for(;x;x&=x-1)z++;return z};
 let R=0;for(let x=0;x<2**T;x++){let m=T;for(let c of C){m=Math.min(m,pop(x^c));if(m<=R)break;}R=Math.max(R,m);}
 return R;
}
let cnt=0,s=1876;
for(let P of [1,2,4,8])for(let k=0;k<=P;k++)for(let i=0;i<35;i++){
 const a=Array.from({length:P},()=>{s=(Math.imul(1664525,s)+1013904223)>>>0;return (s>>>24)%3});
 if(sum(a)>15)continue;if(vector(a,k)!==brute(a,k))throw Error('radius');cnt++;
}
if(cnt!==665)throw Error('count');
for(let k=1;k<=150;k++)for(let T=0;T<=260;T++){
 let P=1;while(P<k)P*=2;
 const a=Array.from({length:P},(_,i)=>Math.floor(T/P)+ +(i<T%P));
 if(vector(a,k)!==scalar(T,k))throw Error('scalar');
}
```
