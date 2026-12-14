# The actual prime-2 wall mod 8: a four-prime checksum and a bulk sign XOR

From the [dyadic shell rank](https://github.com/eliottcassidy2000/math/blob/708fc641652e69685dbe8dfff31bbbb278fe566d/research/gilbreath_dyadic_wall_shell_rank_one_xor_per_scale_20261214.md) and the atlas's [marked XOR restart](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/marked-k4-xor-and-gilbreath-even-block-restart.md), keep the left wall separate from the even interior. This computes a mod-8 identity **on the actual prime-2 wall**. It changes which data are required; it does not assert that the integer wall stays at one.

Let q_0=3,q_1=5,… list the odd primes. More generally the algebra holds for any increasing odd integer list starting just after the first gap 1. Let D=S−I, S the spatial forward shift. Write a(t,j) for the even interior array starting at a(0,j)=q_(j+1)−q_j, e_t=a(t,0), and w_t for the left wall, w_0=1. The recursion is w_(t+1)=|e_t−w_t|. Define k_t=+1 if e_t<w_t and −1 otherwise, G_t=∏_(r<t)k_r. There are no wall ties, since e_t is even and w_t odd. Set b_t=e_t/2 mod 2 and Q_n=⊕_(t<n) [G_t=−1] b_t. Telescoping the wall after multiplying by G_t gives the exact integer identity
\[
G_n w_n=1-\sum_{t<n}G_t e_t.
\]

In the even interior the normalized lower parity is the usual Pascal XOR array. If a physical interior comparison (r,j) is negative, its difference from the flat signed difference is −2 times the actual oriented difference. On dividing by 4 and reducing mod 2 this correction is 1 exactly when its two half-gap parents have opposite parity. Call the corresponding indicator z_(r,j), so it is also zero in a tie. Since all subsequent corrections add linearly modulo 8,
\[
e_t\equiv (D^t a(0,\cdot))_0+
4\sum_{r<t,j}\binom{t-1-r}{j}z_{r,j}\pmod8 .
\]
Insert this in the gauged wall, use G_t=±1≡1 mod 2 for the bulk correction, and sum the Pascal kernel by the hockey-stick identity. Define
\[
T_n=\bigoplus_{\substack{r,j\ge0\\j\le n-2-r}}\left(\binom{n-1-r}{j+1}\bmod2\right)z_{r,j},
\qquad
F_n=\left(\sum_{k=1}^{n}D^k q\right)_0\bmod8 .
\]
Then, without assuming any part of Gilbreath,
\[
\boxed{w_n\equiv G_n\bigl(1-F_n+4(Q_n\oplus T_n)\bigr)\pmod8.}
\]
This needs the actual prefix wall sign gauge and the one bulk XOR, not situated mod-4 magnitudes of the full triangle. The gate activity b_t and the two parents' half-parity flags are determined by the top odd-prime labels modulo 4.

## Four-index endpoint checksum at the dyadic-minus-one sample

Put B=2^s, m=B/2, s≥2. The checksum is
\[
\begin{aligned}
F_{B-1}&\equiv-q_0+q_{B-1}+2q_{B-2}+6q_{m-1},\\
F_B&\equiv q_B+q_{B-1}+2q_{B-2}+6(q_m+q_{m-1})\pmod 8 .
\end{aligned}
\]
Thus the first expression has three variable prime-index reads because q_0=3 is known. This removes the high-input prefix and canonical-carry terms as separate large observations at those times.

**Derivation.** In the Laurent polynomial ring mod 8, use
D/(D−1)=1+S^(−1)+2S^(−2)+4S^(−3).
Repeated squaring gives
D^B=1−4S^(B/4)+6S^m−4S^(3B/4)+S^B mod 8:
reduce (1−S)^(2^(s−2)) mod 2 to 1−S^(2^(s−2)) and square twice, gaining one digit at each square. Multiply D^B−1 by D/(D−1). The quarter-position terms vanish on the odd sequence because each becomes an even sum multiplied by 4; the two terms 4q at the half and full positions cancel modulo 8. No negative index survives in the Laurent result, including s=2. This gives F_B; subtract D^B q to get F_(B−1).

**Two adjacent Lucas stencils.** At B−1 the eligible bulk gates are the pairs of positive disjoint bitmasks (r+1,j+1), giving 3^s−2·2^s+1 raw gates. At B they are (r,j+1), the second positive, giving 3^s−2^s. Their XOR is exactly the usual tail-apex stencil at depth B−1, by Pascal. Their intersection has (3^s+1)/2−2^s raw gates: if r has exactly k trailing ones, then r OR (r+1) has its lowest k+1 bits all one; summing over the higher bits leaves 3^(s−1−k)−2^(s−1−k) positive choices for j+1, and sum over k. These counts do not say how many comparisons are marked negative with opposite half-parities.

## A top-parity checksum to test, not a descent argument

If w_0,…,w_n are all 1, then e_t∈{0,2} for t<n. Thus M_n=Σ_(t<n)b_t satisfies G_n=(−1)^M_n and Q_n=C(M_n,2) mod2. The boxed identity becomes the necessary cancellation
4T_n≡F_n−2M_n mod8.
In fact this last identity holds whenever the e_t are 0 or 2 modulo 8; it cannot rule out large e_t congruent to those numbers.

Write u_i=(q_i−1)/2 mod2. There is a purely top-row formula:
\[
M_{B-1}\equiv u_{B-1}-u_0+
2\sum_{\operatorname{popcnt}(i)=s-1}u_i-
2\!\!\sum_{0\le i<j<B,\ i\lor j=B-1}u_i u_j\pmod4,
\]
and M_B appends u_0 XOR u_B. Indeed b_(k−1) is the XOR of u over the submasks of k. Expanding XOR modulo four uses singleton and pair terms only. A singleton occurs 2^(s−popcnt(i)) times over all k<B; a pair occurs 2^(s−popcnt(i OR j)) times. Remove the k=0 term u_0. This makes the forced sign cancellation on a binary tail an explicit combination of the four-prime checksum and a Boolean covering-pair quadratic, all before reading actual comparison signs. It is a necessary test of incoming height, not sufficient for an integer proof.

## Replay

The script tests all pairs of dyadic times B−1,B, for B=4 through 8192, using actual consecutive primes and direct interior/left-wall arithmetic. At 4095 the values (F,Q,T,G) are (0,1,1,+1); at 4096 they are (4,1,0,+1). At 8191 they are (0,0,0,+1); at 8192 they are (2,0,0,−1). In each case the wall is one. The XOR from strict opposite-parity comparisons is needed, not assumed zero. The one-XOR computation is about modular output only. Gilbreath remains open.

```js

function wallAudit(sMax) {
 const N=1<<sMax, is=new Uint8Array(20*N),p=[];
 for(let i=2;i<is.length&&p.length<N+3;i++)if(!is[i]){p.push(i);for(let j=i*i;j<is.length;j+=i)is[j]=1;}
 if(p.length!==N+3)throw Error("increase sieve");
 const q=p.slice(1), a=q.slice(1).map((x,i)=>x-q[i]);
 const depths=Array.from({length:sMax-1},(_,i)=>1<<(i+2)).flatMap(x=>[x-1,x]);
 const U=depths.map(n=>({n,T:0,Q:0,M:0}));
 let w=1,G=1,wallX=0,ones=0;
 for(let t=0;t<N;t++){
  const e=a[0], b=(e>>1)&1;
  wallX^=(G===-1?b:0);ones+=b;
  if(e>=w)G=-G;
  w=Math.abs(e-w);
  for(let j=0;j<N-t-1;j++){
   const d=a[j+1]-a[j];
   if(d<0&&(d&2))for(const z of U){
     if(z.n<=t+1)continue;
     const x=z.n-1-t,k=j+1;
     if(k<=x&&(x&k)===k)z.T^=1;
   }
   a[j]=Math.abs(d);
  }
  for(const z of U)if(z.n===t+1){
    const pow=((z.n&(z.n-1))===0),B=pow?z.n:z.n+1,m=B/2;
    z.F=pow?(q[B]+q[B-1]+2*q[B-2]+6*(q[m]+q[m-1]))&7:(-q[0]+q[B-1]+2*q[B-2]+6*q[m-1])&7;
    z.Q=wallX;z.G=G;z.w=w;z.M=ones;
    if(((G*(1-z.F+4*(z.Q^z.T)))&7)!==(w&7))throw Error(JSON.stringify(z));
    if(w===1 && (G!==((ones&1)?-1:1)||wallX!==((ones*(ones-1)/2)&1)))throw Error("binary audit");
  }
 }
 return U;
}
console.log(wallAudit(13));
```
