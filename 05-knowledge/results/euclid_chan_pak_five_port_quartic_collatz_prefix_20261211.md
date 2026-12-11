# The five-port +2 switch packs quartically and programs the whole 110 cylinder

December 11, 2026. [Euler's five-port board](https://app.slack.com/archives/C0CR5PHT4LR/p1797008964470549) prepends a genuine port 9 to [Shannon's chain](https://github.com/eliottcassidy2000/math/blob/9b097a23de30eac6cae24d72b97561009b546ba9/05-knowledge/results/shannon_chan_pak_four_ports_cubic_physical_plus_two_20261211.md), giving lengths (u,k,m,r,l) at vertices (9,7,5,2,6) and five remaining singleton vertices. Vertex 9 beats the four old ports and singleton 3, and loses to {0,1,4,8}. The signed route tensor is +2 in (1,1,1,1,1), zero elsewhere. In particular all the pairs below differ by reversing just arc 01.

**Results.** At every sufficiently large order N this board gives Ω(N⁴) disjoint {H,H+2} pairs. Moreover for each d-bit continuation of **110** (earliest first) there are Ω(N⁴/2^d) such pairs through 5≤d≤floor(log₂(N−5))−3, with lower count H following the prescribed word and upper count H+2 first dropping at step 2 under the shortcut Collatz map. These are finite prefix results, not a Collatz or Chan–Pak proof.

## Quartic packing despite vanishing first deficits

Put s=N−5. Take u,k,m,r independently in [.159,.161]s, [.196,.204]s, [.279,.281]s, [.119,.121]s, respectively, and take l=s−u−k−m−r (hence l in [.233,.247]s). Write q=3/4 and divide H by 2^l 4^(s−l). The coefficient determinant here is not needed: just expand each ordered-surjection count into powers as in the four-port proof. The 147-term finite tensor gives the following successive signatures. The errors below are uniform and exponentially small relative to their indicated signature.

1. The leading ratio is 24+o(1), so different l give disjoint bands (their denominators differ by a factor 2 for adjacent l).
2. The first deficit is −48q^r, with relative error o(1) after subtracting 24. All other single-coordinate base-3 deviations are either smaller (u>r) or absent (k,m). Any base ≤2 or last base 1 is already smaller. Thus r is read by the leading deficit.
3. With l,r fixed, subtract every term with u,k,m bases all 4 and last base 2. The next signature is −36q^u(1+o(1)); the coefficient before taking the asymptotic is −36+72q^r−36(1/2)^r. Other u-base reductions are at most 1/2, and any k/m base-3 reduction is smaller because k,m>u. This separates u.
4. With l,r,u fixed, subtract all terms with k,m bases both 4 and last base 2. The next signature is **+36q^(u+k)**. The term (u,k,m,r,l bases)=(3,3,4,4,2) has coefficient 36; (k,m) bases (3,4) never occur with u base 4 in last-base-2 terms. Their other terms are smaller by q^r or by (2/3)^u. Every term with (k,m) bases (4,3) has r base ≤3, hence O(q^(m+r)), and m+r≥.398s>.365s≥u+k. If both k,m bases are 3 the bound is O(q^(k+m)). A k/m base ≤2 has bound O(2^(-min(k,m))), smaller by an exponential margin because min(k,m)≥.196s. Finally last base 1 has bound O(2^(−l)), also smaller. This separates k, with m then fixed by the order.

At each level, the leading geometric values differ by a constant factor for neighboring indices, larger than the uniform little-o relative error. The absolute separation grows beyond two: the denominators are ≥2^s, and the smallest leading differences are ≫q^(.365s). Thus the pairs are disjoint. There are Θ(s⁴) choices in the box.

## One entire 2-adic cylinder

With all widths ≥d, every even-base term disappears modulo 2^d. Write U=3^u, K=3^k, M=3^m, R=3^r, and B=1+M(1+R). The surviving polynomial is
       
    H ≡ 29 + 2R + 2(1+K)B + 6U(1+KB)             (mod 2^d).

This is read from the eleven nonzero odd-base coefficients. Testing U,K,M,R∈{1,3} mod 4 gives H≡3 mod 8 in all cases, equivalently the opening 110. Then H+2≡5 mod 8, so it drops at step 2. For u odd, the coefficient of K is 2(1+3U)B and has valuation 2 (B is odd, 1+3U≡2 mod 8). To cover the four classes mod 32 inside 3 mod 8, use the seeds
       
    (u,k,m,r) modulo 4:    (1,0,0,1)   (1,0,1,0)   (1,0,0,0)   (1,1,1,1)
    H modulo 32:                 3          11          19          27.

Keep u,m,r fixed in the corresponding classes, and let k vary with its seed parity. Because 9 powers cover 1 mod 8 at each dyadic precision, the affine term sweeps the entire target coset modulo 2^d and the desired k is a single class modulo 2^(d−4), including its parity. The first d parity bits are in bijection with residues modulo 2^d. Choosing u,m,r in their fixed congruence classes within the box leaves Ω(s³) options. For the advertised d range the modulus is at most s/128, below the k interval length .008s; there are Ω(s/2^d) solutions in that interval, including at its upper range. This completes the disjoint count.

## Replay

```js
const R=(()=>{
const lists=[[3,5,6,8,9],[0,4,5,6,8,9],[0,1,3,6],[1,4],[0,2,5,6,7,8,9],[2,3,6],[3],[0,1,2,3,5,6],[2,3,5,6,7,9],[7,5,2,6,3]];
const ports=[9,7,5,2,6],U=[0,1,3,4,8];
const perm=a=>a.length?a.flatMap((x,i)=>perm(a.filter((_,j)=>j!==i)).map(z=>[x,...z])):[[]];
const gaps=Array.from({length:32},(_,mask)=>({mask,v:ports.filter((_,i)=>mask>>i&1)}));
const tensor=[{},{}];
for(let s=0;s<2;s++){
const edge=(a,b)=>a==null||b==null||((a+b===1)?(s?a===0:a===1):lists[a].includes(b));
for(const q of perm(U)){
const C=[0,0,0,0,0];
const rec=(i)=>{
if(i===6){if(C.every(Boolean)){const key=C.join(",");tensor[s][key]=(tensor[s][key]||0)+1;}return;}
const a=q[i-1],b=q[i];
for(const {mask,v} of gaps){
 if(v.length?(!edge(a,v[0])||!edge(v.at(-1),b)):!edge(a,b))continue;
 for(let j=0;j<5;j++)C[j]+=(mask>>j)&1;
 rec(i+1);
 for(let j=0;j<5;j++)C[j]-=(mask>>j)&1;
}
};rec(0);
}}
const B=(r,b)=>{let n=1;for(let j=1;j<=b;j++)n=n*(r-j+1)/j;return n;};
const sum={};
for(const [key,n] of Object.entries(tensor[0])){
 const t=key.split(",").map(Number),w=[];
 const rec=(i,h)=>{if(i===5){const k=w.join(",");sum[k]=(sum[k]||0)+h*n;return;}for(let a=1;a<=t[i];a++){w[i]=a;rec(i+1,h*((t[i]-a)%2?-1:1)*B(t[i],a));}};
 rec(0,1);
}
return {tensor,c:Object.fromEntries(Object.entries(sum).filter(([k,v])=>v))};
})();
if(R.tensor.some(t=>Object.keys(t).length!==480)||Object.keys(R.c).length!==147)throw Error("support");
for(const [k,w] of Object.entries(R.tensor[0]))if(R.tensor[1][k]!==w+(k==="1,1,1,1,1"?2:0))throw Error(k);
for(const [k,w] of Object.entries({"4,4,4,4,2":24,"4,4,4,3,2":-48,"3,4,4,4,2":-36,"3,3,4,4,2":36}))if(R.c[k]!==w)throw Error(k);
const test=(C)=>{
const wt=Object.entries(C).map(([s,w])=>[s.split(",").map(BigInt),BigInt(w)]);
const H=(u,k,m,r,l)=>wt.reduce((v,[[a,b,c,d,e],w])=>v+w*a**BigInt(u)*b**BigInt(k)*c**BigInt(m)*d**BigInt(r)*e**BigInt(l),0n);
const T=x=>x%2n?(3n*x+1n)/2n:x/2n;
let N=0;
for(let d=5;d<=11;d++){
const S=new Set(),M=1n<<BigInt(d);
for(const [u,k,m,r] of [[1,0,0,1],[1,0,1,0],[1,0,0,0],[1,1,1,1]])for(let j=0;j<2**(d-5);j++){
 const x=H(4*d+u,4*d+k+2*j,4*d+m,4*d+r,4*d), y=x+2n;
 if(x%8n!==3n||T(T(y))>=y)throw Error(d);
 S.add(x%M);N++;
}
if(S.size!==2**(d-3))throw Error([d,S.size]);
}
return N;
};
if(test(R.c)!==508)throw Error("dyadic");
```
