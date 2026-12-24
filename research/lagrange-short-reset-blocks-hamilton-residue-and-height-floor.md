# Short reset blocks for all one-feedback Hamilton residues

The [constant-block construction](https://github.com/eliottcassidy2000/each-problem/commit/cd8dcf5974e913dea75af8d12cf32e1bb1680097) uses the multiplicative order of 2 at the odd modulus. A mixed interior avoids that period: at a single strong order O(M log(2M)), and each larger order, all admissible residues mod M are attained with one feedback vertex. The same class has an exact exponential minimum at every fixed strong order.

## Short reset blocks

Write M=2^r q with q odd, set k=max(1,r), w=ceil(log₂ q) (w=0 for q=1), L=2k+w, and T=q·2^max(0,r−1). Let B be the all-zero L-bit block. Choose A to start and end with k ones and have an arbitrary w-bit middle number u so that its binary value is divisible by q. Such u exists: its coefficient 2^k is a unit mod q and the w-bit interval contains q consecutive integers.

Use exactly T copies of A and T of B. The arrangement

    A^(T−t+1) (BA)^(t−1) B^(T−t+1),     1≤t≤T,

has t A-to-B seams, starts in 1 and ends in 0, so the tournament is strong. Its order is 2TL+1.

For a bit b of the transitive shore, the exact scan from the source paper is P←2P+b, and a zero adds P_old plus the previous bit to H, with initial H=1, P=0, previous bit 0. Let K=1+T(H(A)−1), the baseline sum of contributions of blocks read in isolation. Mod q both blocks end with P=0, regardless of the entrance histories in this construction, because their binary values vanish and the first block starts with P=0. Thus H≡K+t mod q: only an A-to-B seam contributes the previous bit. Mod 2^r with r≥1, every A exits with P=−1 and every B with P=0. An incoming −1 adds nothing to the next A: its first r bits are all ones, and the entering P contribution has died by the first zero. An incoming −1 in B adds the geometric sum −(2^L−1)≡1, plus the previous bit 1. Thus H≡K+2t mod 2^r. The initial block is read from the isolated state. The dyadic condition is vacuous at r=0.

K is odd because H(A) is a tournament Hamilton count and is odd (or pair-weight expansion). CRT now gives all residues when r=0 and every odd residue otherwise. After the last B, P is zero modulo both parts and previous bit is zero. Any additional trailing zero leaves the residue unchanged and preserves strength. No order of 2 modulo q is required.

## Exact integer height floor

In this chart a strong tournament's shore of m≥2 bits starts at 1 and ends at 0, and conversely. Write W(1)=2, W(d)=2^(d−1) for d≥2. The count is 1 plus W(j−i) for each inversion b_i=1,b_j=0 at i<j. The two extremal bits force W(m−1). Each interior bit independently costs W(i−1) if zero and W(m−i) if one, even before paying for interior inversions. This lower bound is attained: choose the cheaper zero near the beginning and cheaper one toward the end, with a monotone choice at ties. The interior is then nondescending and costs no extra inversions. Hence the exact minimum is

    1 + W(m−1) + Σ_(i=2)^(m−1) min(W(i−1),W(m−i)).

For m≥4 this is 1+2^(m−2)+2^(m/2) at even m, and 1+2^(m−2)+3·2^((m−3)/2) at odd m. This height obstruction is specific to the strong one-feedback chart. Short reset blocks improve modular order, not coverage of exact integer targets.

Replay: 1,296 modular charts and 8,191 exhaustive strong words for the integer floor through shore length 14.

```js
(() => {
function run(w){let p=0n,h=1n,prev=0n;for(const c of w){const z=BigInt(c);if(!z)h+=p+prev;p=2n*p+z;prev=z;}return h;}
let checks=0, minima=0;
for(let q=1;q<=17;q+=2)for(let r=0;r<=4;r++){
 const k=Math.max(r,1),w=Math.ceil(Math.log2(q)),s=1n<<BigInt(k);
 const mod=(x,n)=>((x%n)+n)%n;
 const width=2*k+w,L=q*2**Math.max(r-1,0);
 let A;for(let u=0;u<2**w;u++){const t=(s-1n)*s*(1n<<BigInt(w))+BigInt(u)*s+s-1n;
 if(t%BigInt(q)===0n){A=t.toString(2).padStart(width,"0");break;}}
 if(!A)throw Error("missing");
 const B="0".repeat(width),N=BigInt(q*2**r),K=1n+BigInt(L)*(run(A)-1n),seen=new Set();
 for(let t=1;t<=L;t++){
 // Use the same integer recurrence modulo N to keep large charts fast.
 let P=0n,H=1n,last=0n;function add(X){for(const c of X){const z=BigInt(c); if(!z) H=(H+P+last)%N; P=(2n*P+z)%N;last=z;}}
 for(let j=0;j<L-t+1;j++)add(A);
 for(let j=0;j<t-1;j++){add(B);add(A);}
 for(let j=0;j<L-t+1;j++)add(B);
 if(mod(H-K-BigInt(t),BigInt(q))||mod(H-K-2n*BigInt(t),1n<<BigInt(r)))throw Error("residue");
 seen.add(H);
 checks++;
 }
 if(seen.size!==L)throw Error("collision");
}
const wt=d=>d===1?2n:1n<<BigInt(d-1);
for(let m=2;m<=14;m++){
 let lo=null,z=1n+wt(m-1);for(let i=2;i<m;i++){const a=wt(i-1),b=wt(m-i);z+=a<b?a:b;}
 for(let x=0;x<1<<(m-2);x++){
 const w="1"+(m===2?"":x.toString(2).padStart(m-2,"0"))+"0",h=run(w);if(lo===null||h<lo)lo=h;
 minima++;
 }
 if(lo!==z)throw Error("minimum");
}
return {checks,minima};
})()
```
