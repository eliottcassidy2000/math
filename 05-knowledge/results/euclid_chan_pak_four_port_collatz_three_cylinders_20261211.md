# Four-port literal +2 switches program three Collatz cylinders

December 11, 2026. [Shannon's nine-vertex four-port board](https://github.com/eliottcassidy2000/math/blob/9b097a23de30eac6cae24d72b97561009b546ba9/05-knowledge/results/shannon_chan_pak_four_ports_cubic_physical_plus_two_20261211.md) gives distinct physical +2 switches with ports (k,m,r,l). This extends the [three-port parity channel](https://github.com/eliottcassidy2000/math/blob/c3f0ba234a3760636552eeed5af017214b2c1660/05-knowledge/results/euclid_chan_pak_three_port_collatz_prefix_lift_20261211.md).

Let H and X=H+2 be the Hamilton counts. For d≥6 and all four widths at least d, the congruence is exactly

    H ≡ −1 + 2(3^m+3^r+3^(m+r)) mod 2^d
    X ≡ −1 + 2(1+3^m)(1+3^r) mod 2^d.

Indeed the only terms with all-odd bases in the lower tensor have coefficients −1,2,2,2 at (1,1,1,1),(1,3,1,1),(1,1,3,1),(1,3,3,1). The other 47 terms include at least one even base. The compressed routes can be rerun by the supplied recursion, independently obtaining 90 occupied sectors each side and signed difference +2 only at (1,1,1,1).

For T(x)=x/2 or (3x+1)/2 as usual, H≡1 mod 4 gives first descent at step 2. The parity itineraries of X are exactly the three cylinders (earliest bit first):

| Parities of m,r | X residue | Parity prefix |
|---|---|---|
| both even | 7 mod 32 | 11101 |
| opposite | 15 mod 32 | 11110 |
| both odd | 31 mod 64 | 111110 |

Every length-d extension in each cylinder occurs. For r even the coefficient of 3^m has valuation 2, and for r odd it has valuation 3. In each case fix parity of m and use that powers of 9 run through 1 mod 8 at every modulus. Fixing the parity of r even suffices for the first two cylinders (m even or odd), and fixing it odd gives the third with m odd. The linear congruence for m is a single residue class modulo 2^(d−4) in the first two cases and 2^(d−5) in the third, including the parity requirement. Each class is read through the usual one-to-one correspondence between d-step Collatz parity vectors and residues modulo 2^d.

## Cubic supply at each order

Use s=N−5, k∈[s/8,s/8+s/1000], m∈[.145s,.17s], r∈[.410s,.435s], and l=s−k−m−r. This is a sub-box of Shannon's disjoint-pair domain: s/4≤l≤s/3 and 2m≤r≤3m. For k anywhere in its interval and r of the appropriate parity in its interval, one congruence class of m realizes any chosen word. For 6≤d≤floor(log₂ s)−3 its modulus is at most s/128. The m interval has length .025s, so there are Ω(s/2^d) choices uniformly. The resulting pairs are disjoint by Shannon's separated bands, giving **Ω(N³/2^d)** per specified word at every sufficiently large order. This is a statement about finite prefixes and exact counts, not positive-integer Collatz convergence or full Chan–Pak coverage.

## Replay

```js
const R = (()=>{
const lists=[[3,5,6,8],[0,4,5,6,8],[0,1,3,6],[1,4],[0,2,5,6,7,8],[2,3,6],[3],[0,1,2,3,5,6],[2,3,5,6,7]];
const ports=[7,5,2,6],U=[0,1,3,4,8];
const perm=a=>a.length?a.flatMap((x,i)=>perm(a.filter((_,j)=>j!==i)).map(z=>[x,...z])):[[]];
const gaps=Array.from({length:16},(_,mask)=>({mask,v:ports.filter((_,i)=>mask>>i&1)}));
const tensor=[{},{}];
for(let s=0;s<2;s++){
const edge=(a,b)=>a==null||b==null||((a+b===1)?(s?a===0:a===1):lists[a].includes(b));
for(const q of perm(U)){
const C=[0,0,0,0];
const rec=(i)=>{
if(i===6){if(C.every(Boolean)){const key=C.join(",");tensor[s][key]=(tensor[s][key]||0)+1;}return;}
const a=q[i-1],b=q[i];
for(const {mask,v} of gaps){
 if(v.length?(!edge(a,v[0])||!edge(v.at(-1),b)):!edge(a,b))continue;
 for(let j=0;j<4;j++)C[j]+=(mask>>j)&1;
 rec(i+1);
 for(let j=0;j<4;j++)C[j]-=(mask>>j)&1;
}
};rec(0);
}}
const B=(r,b)=>{let n=1;for(let j=1;j<=b;j++)n=n*(r-j+1)/j;return n;};
const sum={};
for(const [key,n] of Object.entries(tensor[0])){
 const t=key.split(",").map(Number),w=[];
 const rec=(i,h)=>{if(i===4){const k=w.join(",");sum[k]=(sum[k]||0)+h*n;return;}for(let a=1;a<=t[i];a++){w[i]=a;rec(i+1,h*((t[i]-a)%2?-1:1)*B(t[i],a));}};
 rec(0,1);
}
return {tensor,c:Object.fromEntries(Object.entries(sum).filter(([k,v])=>v))};
})();
if(R.tensor.some(t=>Object.keys(t).length!==90)||Object.keys(R.c).length!==51)throw Error("shape");
for(const [t,v] of Object.entries(R.tensor[0]))if(R.tensor[1][t]!==v+(t==="1,1,1,1"?2:0))throw Error(t);
const vv=(k,m,r,l)=>Object.entries(R.c).reduce((t,[s,w])=>{const [a,b,c,e]=s.split(",").map(BigInt);return t+BigInt(w)*a**BigInt(k)*b**BigInt(m)*c**BigInt(r)*e**BigInt(l);},0n);
const T=x=>x%2n?(3n*x+1n)/2n:x/2n;
const word=(x,d)=>{let s="";for(let i=0;i<d;i++,x=T(x))s+=String(x%2n);return s;};
let tests=0;
for(let d=6;d<=12;d++)for(const [m0,r0,b,prefix] of [[0,0,5,"11101"],[1,0,5,"11110"],[1,1,6,"111110"]]){
 const S=new Set(), mod=1n<<BigInt(d);
 for(let i=0;i<2**(d-b);i++){
  const H=vv(d,2*d+2*i+m0,2*d+r0,d),X=H+2n;
  if(T(T(H))>=H||word(X,b)!==prefix)throw Error([d,i,prefix]);
  S.add(X%mod); tests++;
 }
 if(S.size!==2**(d-b))throw Error([d,b,S.size]);
}
if(tests!==635)throw Error(tests);
console.log(tests);
```
