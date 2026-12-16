# The down/up left edge stops at six labels, but reaches a sharp 8/K density

The [five-label catalogue](https://github.com/eliottcassidy2000/math/blob/4d159f42649bc809dacb7501d7e5df4e540ad879/research/gilbreath-left-edge-deletion-rigidity-sharp-five-labels.md) 0,6,10,11,22 gives down/up on the first two comparisons of every four-label subset, despite the full-triangle obstruction. This behaviour stops exactly at **six labels**. At any depth d≥3, having at least d+3 labels rules out either mixed word in the first two left-edge comparisons of every (d+1)-subset: any four of the first six labels can be extended with d−3 later labels. This does not assert an exact cutoff for the *whole* left-edge profile at greater depth.

More quantitatively, suppose every four-label subset starts with a strictly **down** left comparison, but impose no restriction on its next sign. Among K labels the number with strict down/up is at most

    C(K−1,3) + C(K−2,3).

A construction realizes C(K−1,3)+C(K−3,3) of them. Thus the maximum fraction with down/up has sharp leading term **8/K**, twice the leading term in the uniformly hereditary full comparison model at order 3.

## Exact six-label obstruction

Take any six labels and write a,b,c,d,e for the five adjacent positive gaps. On the first five labels, the exact five-label criterion for down/up forces d>a+b. But the four-label choice of indices 0,1,4,5 has initial down comparison precisely when b+c+d<a. This contradicts d>a+b. Five labels work by the cited explicit witness, so six is sharp. For the up/down word the cited five-label obstruction already suffices.

## Density and example

If every quadruple starts down, then *every triple of the first K−1 labels* has descending consecutive chosen gaps: extend it by the final label. On any quadruple entirely in those first K−1 labels, every order-two comparison is therefore down, not just the one on the left. Reflect and negate the first K−1 labels. All its order-two differences now go up. Its signed order-three differences keep their sign under this reflection, while in the original down catalogue a next comparison up means the signed order-three difference was negative. By the [first-reversal adjacency law](https://github.com/eliottcassidy2000/math/blob/206207ca4637f494dd0b0f5a1d4d669093b851fd/research/ramanujan-gilbreath-hereditary-reversal-sparse-sharp-density.md), such a quadruple uses **adjacent first two labels in the original list**. There are at most C(K−2,3) such quadruples. Quadruples containing the final label contribute at most C(K−1,3).

For the lower bound, take the first K−1 labels to be the negated reverse of 1,2,…,2^(K−2), where the ellipsis denotes consecutive powers of two. The reflected catalogue has positive signed order-two differences on all triples. Its order-three difference is negative exactly when its **last two labels are adjacent** and its gap in exponents from the third-last to the second-last is ≥2. Indeed the two largest terms then combine to minus the second-last label, and the third-last contribution is at most three quarters of that label. If the last two are not adjacent, their combined contribution is positive and dominates; if also the third-last is adjacent then the combination with that term is positive even after subtracting the smallest label. Counting gives C(K−3,3) quadruples. Finally append any separate label so high that the last gap on every quadruple containing it is greater than twice the sum of the other two gaps. Then all C(K−1,3) such quadruples are down/up, preserving the first comparison since it does not read that last label.

This is a selected-catalogue count, not a probability law for the unknown subset in the [consecutive-prime sieve](https://www.impan.pl/shop/publication/transaction/download/product/83188). The first three labels of a quadruple are enough to certify the first direction, but a terminal exception can evade the hereditary test without changing that read. This does not realize a prescribed prime block or say anything about the distinguished left edge anchored at 2.

## Replay
```js

function C(n,k){if(k<0||k>n)return 0;let v=1;for(let i=1;i<=k;i++)v=v*(n+1-i)/i;return v;}
function each4(n,f){for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)for(let k=j+1;k<n;k++)for(let l=k+1;l<n;l++)f(i,j,k,l);}
function read(t){const [a,b,c]=[t[1]-t[0],t[2]-t[1],t[3]-t[2]];return [b-a,Math.abs(c-b)-Math.abs(b-a)];}
for(const K of [5,6,7,9,12,19,24]){
 const x=Array.from({length:K-1},(_,i)=>-(2**(K-2-i)));x.push(2**(K+1));
 let earlier=0,later=0;each4(K,(...I)=>{const [a,b]=read(I.map(i=>x[i]));if(a>=0)throw Error("left first sign");if(b>0){if(I[3]===K-1)later++;else earlier++;}});
 if(later!==C(K-1,3)||earlier!==C(K-3,3))throw Error("counts");
}
each4(5,(...I)=>{const [a,b]=read(I.map(i=>[0,6,10,11,22][i]));if(a>=0||b<=0)throw Error("five label witness");});

```
