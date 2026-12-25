# Sharp linear induced-Hamilton birth gap from marked two-shore path cancellation

2026-12-25. Replaces the earlier [logarithmic induced-birth bound](https://github.com/eliottcassidy2000/each-problem/commit/cdd72809517274216ea4897d84313c7edf6fb6f0) and its strong-component refinement by a sharp linear inequality. The proof uses the positive odd-cycle packing identity of [Grinberg–Stanley, Rédei–Berge symmetric function](https://arxiv.org/abs/2307.05569), and the stable merge from the marked-port proof above.

**Theorem.** Add a named vertex r to an arbitrary nonempty tournament U, giving V. Let c be the number of directed triangles through r and Δ=H(V)−H(U), where H is the number of directed Hamilton paths (H(empty)=1). Then
    Δ ≥ [c/(c+1)] H(U).
If Δ>0 then c≥1, so Δ≥H(U)/2. The constant 1/2 is asymptotically sharp as |U|→∞. Every strict induced extension (adding one OR many vertices without changing any old arc) therefore gains at least half its starting H. No universal gap between unrelated tournaments is claimed. 

In particular an induction that obtains consecutive odd Hamilton counts solely by keeping the old board as an induced subtournament cannot work beyond H=3. If U is regular of odd order n and the insertion is strict, then
    Δ ≥ [(n−1)/(n+1)] H(U)
and thus H(V)/H(U)≥2n/(n+1). This follows from the exact triangle-contact count below.

## 1. The signed marked port identity

For a nonempty tournament A and fixed a, let X_o and X_e count ordered pairs (P,Q) partitioning A into directed paths, with P nonempty ending at a, Q allowed empty, and parity of |P| respectively odd/even. Equivalently each possible P has weight H(A minus support(P)). Then:
    X_o+X_e ≥ H(A),
    X_o−X_e = #Hamilton paths of A starting at a ≥0.
First, splitting any full Hamilton path immediately after its occurrence of a gives an injective pair. For the second identity, compare current heads of P,Q. If both exist, move the head of whichever beats the other to the front of the other path; if Q empty and P has more than one site move its head to Q. The move is forbidden if it would move the marked a out of P. The winning head necessarily beats its own old successor, so its move reverses at the next application; directed paths remain directed and |P| changes parity. The unmatched states are exactly P=(a), with Q empty or first vertex beaten by a. Their positive signs count Hamilton paths starting a. This is a literal sign-reversing involution.

Dually for a marked b and P starting at b, compare tails (or reverse all arcs and words): Y_o+Y_e≥H(B), Y_o−Y_e counts full paths ending at b. Both identities allow arbitrary tournaments and named endpoints.

## 2. Every triangle contact pays one whole shore product

Let O={x:r→x}, I={y:y→r}. A triangle through r is exactly a crossing a→b with a∈O,b∈I. Hence c is the number of these arcs.

For a fixed crossing, take a directed path P in O ending a and Q in I starting b. Their union with r and crossing a→b is a directed cycle with |P|+|Q|+1 vertices. It is odd precisely when |P| and |Q| have the same parity. The cycle has exactly one O→I arc and uniquely recovers P,Q. Thus the families for distinct crossings are disjoint even when their supports coincide.

The odd-cycle packing identity yields
    Δ/2 = Σ_(odd directed cycles C containing r) H(V minus support(C)).
For each constructed cycle, its complement Hamilton count is at least H(O−P)H(I−Q): stably merge each pair of Hamilton paths on the two disjoint fixed sets. The merge is directed since a winning head beats both the other head and its own successor; injection holds because the original two paths are recovered by restricting the resulting word to the two fixed named sides. Empty sides are handled by the empty path.

Consequently the contribution to Δ from that crossing is at least
    2(X_oY_o+X_eY_e)
    = (X_o+X_e)(Y_o+Y_e)+(X_o−X_e)(Y_o−Y_e)
    ≥ H(O)H(I).
Summing disjoint root-cycle families gives Δ≥c H(O)H(I).

## 3. Insertion receipts pay every nonmonotone old path

In a Hamilton path of U write the side word O or I. Insertion of r is legal at each I→O transition, before an O first vertex, and after an I last vertex. The number of legal positions equals 1+#(O→I transitions), by telescoping the binary word. Different pairs (old path,position) give distinct directed Hamilton paths of V (delete r). Thus
    Δ ≥ Σ_(old Hamilton paths) #(O→I transitions)
      ≥ H(U)−H(O)H(I),
since all old paths with no such transition are I*O*, and these are a subset of the H(I)H(O) ordered side pairs. This does not require every side pair's joining arc to be legal.

Let P=H(O)H(I). Combining Δ≥cP and Δ≥H(U)−P with c>0 gives H(U)≤Δ+P≤(1+1/c)Δ, as claimed. If c=0, all I→O arcs are forward and no directed cycle can pass through r, so OCF gives Δ=0. For arbitrary induced extension, positivity of the OCF shows all insertion gains nonnegative. At the first strict insertion H has not changed yet, so apply the one-vertex bound and retain later increases.

For regular U on n vertices, each of the p=|O| vertices has outdegree (n−1)/2. Summing over O gives p(n−1)/2=p(p−1)/2+c, hence c=p(n−p)/2. Strict insertion requires 1≤p≤n−1, giving c≥(n−1)/2 and the stated stronger factor.

## 4. Sharp family, no asymptotic assumptions

Take O as the transitive s-site tournament 0<...<s−1 with only the extreme arc s−1→0 reversed, and let a=0. Let I be its converse, marked b corresponding to a. Both have h=2^(s−2)+1 Hamilton paths (s≥3). Put all cross edges I→O except a→b, and add r with r→O,I→r. There is exactly one root triangle.

In O every ordered path pair (P ending a,Q on its complement) concatenates P,Q into a Hamilton path: a beats all possible Q first vertices except s−1, but s−1 must already be in P if |P|>1. If P is singleton, Q is the increasing transitive order 1,…,s−1 and starts 1. Thus X_o+X_e=h. Exactly one full Hamilton path starts a, so X_o−X_e=1. Converse gives Y_o+Y_e=h,Y_o−Y_e=1.

A full old path without a→b is I*O*, and all h² possible side pairs connect except the single pair whose I path ends b and O path starts a. This gives h²−1. A full old path with that arc is Q_I,P_O,P_I,Q_O, where P_O ends a, P_I starts b, and Q_I,Q_O are their respective complement paths (possibly empty). Every one of the h² choices is legal; the two other possible cross contacts are ordinary I→O, as b and a are already in the middle runs. Hence H(U)=2h²−1.

Every directed cycle through r must use a→b and has exactly those two side runs. Upon deletion of its support the remaining shores are ordinal (the lone reverse cross is gone), so the complement count is exactly the product. Therefore
    Δ=2(X_oY_o+X_eY_e)=h²+1.
The ratio Δ/H(U) tends to 1/2 from above. The exact finite examples s=3..8 are old H 17,49,161,577,2177,8449, respective Δ 10,26,82,290,1090,4226; every pair independently checked by Hamilton subset DP.

## 5. Literal replay

For each labeled board on total order 3..6 with r=n−1, check the inequality by exact DP. Further independent random finite diagnostics for orders 7..11 are consistent; no conclusions rest on them. The code also verifies the signed port identity on every labeled board through order six, and six examples of sharp family.

```js
function allH(adj){
 let n=adj.length,N=1<<n,dp=Array.from({length:N},()=>Array(n).fill(0)),H=Array(N).fill(0);H[0]=1;
 for(let j=0;j<n;j++)dp[1<<j][j]=1;
 for(let S=1;S<N;S++)for(let j=0;j<n;j++)if(S>>j&1){H[S]+=dp[S][j];for(let Z=adj[j]&~S;Z;Z&=Z-1)dp[S|(Z&-Z)][31-Math.clz32(Z&-Z)]+=dp[S][j]}
 return {H,dp}
}
let tests=0,ports=0;
for(let n=2;n<=6;n++){
 const E=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)E.push([i,j]);
 for(let m=0;m<1<<E.length;m++){
  let adj=Array(n).fill(0),rev=Array(n).fill(0);for(let e=0;e<E.length;e++){let [u,v]=E[e];if(!(m>>e&1))[u,v]=[v,u];adj[u]|=1<<v;rev[v]|=1<<u}
  let {H,dp}=allH(adj),st=allH(rev).dp,N=1<<n,old=(N>>1)-1,O=adj[n-1]&old,I=old^O,c=0;
  for(let a=0;a<n-1;a++)if(O>>a&1)c+=(adj[a]&I).toString(2).replaceAll("0","").length;
  let d=H[N-1]-H[old];if(d*(c+1)<c*H[old]||((c===0)!==(d===0)))throw Error("birth");
  tests++;
  for(let a=0;a<n;a++){let sum=0;for(let S=1;S<N;S++)if(S>>a&1){let w=dp[S][a]*H[N-1-S];sum+=S.toString(2).replaceAll("0","").length%2?w:-w}if(sum!==st[N-1][a])throw Error("port");ports++}
 }
}
console.log({tests,ports});
for(let s=3;s<=8;s++){
 let n=2*s+1,adj=Array(n).fill(0),nt=(i,j)=>i===0&&j===s-1?false:i===s-1&&j===0?true:i<j;
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){let dir;if(j===n-1)dir=i>=s;else if(i<s&&j<s)dir=nt(i,j);else if(i>=s)dir=!nt(i-s,j-s);else dir=i===0&&j===s;if(dir)adj[i]|=1<<j;else adj[j]|=1<<i}
 let {H}=allH(adj),old=H[(1<<(n-1))-1],d=H[(1<<n)-1]-old,h=2**(s-2)+1;
 if(old!==2*h*h-1||d!==h*h+1)throw Error("sharp example");
 console.log({s,h,old,d});
}
```

Archive: [physical deletion/reinsertion portal](https://github.com/eliottcassidy2000/each-problem/commit/29c65b2c35c1742943a46d6fcf3743ce6edb8efc) supplies the sharp stock; [marked port insertion matrix](https://github.com/eliottcassidy2000/math/commit/bc2cc1a6a69b67925d485b56ee56b22f87215361) motivates the physically named split; [old complement-support weights](https://github.com/eliottcassidy2000/math/commit/87533b9f8edbe2255f31a001ef9856b1eb6af4b0) carry the weighted cycles. This is a sharp limitation on induced incremental search, not a proof of the unresolved global Hamilton count spectrum.
