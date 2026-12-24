# Two inflated shores never give scalar alternating Hamilton transfer

The [one-inflated-shore classification](https://github.com/eliottcassidy2000/each-problem/commit/6e025ce661d7ae673d4b7cb518a30bc879674469) asks what happens to odd-order T=C3[A,B,c] with A→B→c→A and both |A|,|B|≥2. The answer is **never scalar**. The singleton diagonal settles the odd/odd case; one summed cross-port then rules out the even/even case.

Write a=|A|, b=|B|, h=H(A), k=H(B). For any module S let Q_S count ordered two nonempty Hamilton path pieces covering S, and R_S the same count signed by (−1)^(size of first piece). Put q_A=Q_A/h, q_B=Q_B/k. Joining the two pieces of a full Hamilton path gives a−1 cuts in A, so q_A≥a−1, and similarly q_B≥b−1.

One exact parity identity is R_S=0 for S of odd size and R_S=−2H(S) for even size. Indeed, in the squarefree ring the tournament path polynomial P_S(z) satisfies P_S(z)P_S(−z)=1: use the odd-cycle-pack factorization, where each singleton or odd-cycle factor cancels with its sign reversal. The full coefficient is R_S plus the empty-first and empty-last terms. This proof also shows why even shores differ from odd ones.

## One diagonal and one sum of off-diagonal contacts

There are three all-intact run words ABC, BCA, CAB (C denotes c), one split-A word ABCA, one split-B word BCAB, and one both-split word ABCAB. Store literal disjoint two-piece covers when a run repeats. It follows that

    H(T) = 3hk + Q_A k + h Q_B + Q_A Q_B.

For the alternating transfer use index 0 for the first path position. Its diagonal for c and the sum L_AB over its A-to-B consecutive contacts are

    M_cc = (2+(−1)^b)hk + (−1)^b R_A k + h R_B + R_A R_B,
    L_AB = −R_A(k+Q_B) + (−1)^a R_B(h+Q_A).

For the second equation, the intact AB edges in ABC and CAB have opposite position signs and cancel. In the split-A word their sign is (−1)^(|A₁|−1); in the split-B word it is (−1)^(a+|B₁|). The both-split word carries both contacts. These are sums of actual off-diagonal entries (a global sign convention for those entries would not change vanishing).

Since T is odd, a and b have the same parity and tr M=H(T). Scalarity forces M_cc=H(T)/(a+b+1) and L_AB=0.

* **Odd/odd.** M_cc=hk. But H(T)/(hk)≥ab+2>a+b+1 because (a−1)(b−1)>0. This is a strict singleton-diagonal obstruction.
* **Even/even.** M_cc=3hk and L_AB=2hk(q_B−q_A). Thus scalarity requires q_A=q_B=q and (1+q)²=3(a+b)+1. Let u=1+q. This is rational and its square is integral, hence u is integral, and is odd since a+b is even. Also u≥max(a,b), so u²≤6u+1, implying u≤6. For u=3 the required a+b is not integral, u=1 is too small, and u=5 requires a+b=8 with a,b≤5 and both even. Only (4,4) remains, with q=4. For a four-site tournament having t directed triangles, H=1+2t and Q+2H=16+8t by coloring each odd-cycle pack atom and each leftover vertex by one of the two ordered pieces. So q=4 would force t=5/2, impossible.

Together with the cited one-shore result this classifies the odd-order cyclic three-module family with at least one singleton: only C3 and C3[C3,1,1], up to the cyclic placement of the unique inflated shore. The case of three nonsingleton modules is not included. Replay: 4,557 explicit path sums with local subset-cover counts, all labeled shores through the 4×4 case and sampled 2×6 cases.

```js
(() => {
function board(n,m){const F=Array.from({length:n},()=>Array(n).fill(0));let t=0;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){F[i][j]=m>>t++&1;F[j][i]=1-F[i][j];}return F;}
function cov(A){const n=A.length,M=(1<<n)-1, f=Array.from({length:M+1},()=>Array(n).fill(0));
 for(let i=0;i<n;i++)f[1<<i][i]=1;
 for(let s=1;s<=M;s++)for(let i=0;i<n;i++)if(f[s][i])for(let j=0;j<n;j++)if(!(s>>j&1)&&A[i][j])f[s|1<<j][j]+=f[s][i];
 const h=f.map(r=>r.reduce((a,b)=>a+b,0));let q=0,r=0;
 for(let s=1;s<M;s++){const z=h[s]*h[M^s];q+=z;r+=s.toString(2).replace(/0/g,"").length%2?-z:z;}
 return [h[M],q,r];
}
let checks=0;
for(const [a,b] of [[1,1],[1,3],[2,2],[2,4],[3,3],[4,4],[2,6]])for(let i=0;i<(a===6?128:1<<(a*(a-1)/2));i++)for(let j=0;j<(b===6?128:1<<(b*(b-1)/2));j++){
 const A=board(a,i),B=board(b,j),[h,q,r]=cov(A),[g,p,s]=cov(B),n=a+b+1,c=n-1;
 const parity=(-1)**a;
 const arc=(i,j)=>i<a?(j<a?A[i][j]:j<c):(i<c?(j>=a&&j<c?B[i-a][j-a]:j===c):j<a);
 let H=0,M=0,L=0;
 function dfs(S,d,u,m,l){if(d===n){H++;M+=m;L+=l;return;}
 for(let v=0;v<n;v++)if(!(S>>v&1)&&(u<0||arc(u,v)))dfs(S|1<<v,d+1,v,m+(v===c?(-1)**d:0),l+(u>=0&&u<a&&v>=a&&v<c?(-1)**(d-1):0));}
 dfs(0,0,-1,0,0);
 if(r!==(a%2?0:-2*h)||s!==(b%2?0:-2*g)||H!==3*h*g+q*g+h*p+q*p||
 M!==(2+parity)*h*g+parity*r*g+h*s+r*s||L!==-r*(g+p)+parity*s*(h+q))throw Error([a,b,i,j,H,M,L]);
 checks++;
}
return checks;
})()
```
