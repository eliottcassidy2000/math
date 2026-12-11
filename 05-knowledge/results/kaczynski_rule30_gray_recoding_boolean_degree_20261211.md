# How nonlinear must minimum-lookahead Rule 30 Gray recoding be?

[Hadamard's affine obstruction](hadamard_rule30_affine_pivot_gray_obstruction_20261211.md) distinguishes XOR recoding from arbitrary Boolean decoding. With the **minimum** sorted prefix budget (2,3,...,k,k), the optimal maximum Boolean degree in the physical pivot bits is exactly k−2 for 4≤k≤20, **except at k=14, where it is 11 rather than 12**. At every depth k≥20 the minimum-budget degree is at least 18. These finite-depth assertions are exact, via a prefix-mask certificate. No linear-in-k lower bound beyond depth twenty, and no analogous lower bound for surplus lookahead, is claimed.

## A general upper bound and a phase test

By [minimum-budget rigidity](hadamard_rule30_gray_pivot_prefix_budget_20261211.md), the candidate outputs are the usual reflected bits at some common time phase c, up to complements and permutation. Let j be a prefix depth, N=2^(j−1), and u the lower time residue. If x_j is the j-th physical pivot, the unshifted highest binary time bit is x_j XOR H(u), where H(u)=B_u(A_j) is its first-half value. Shifting time by c∈[0,N) changes it to

    x_j XOR H(u) XOR [u≥N−c].

The adjacent top Gray bit adds to that exactly the highest bit of (u+c) mod N. The two highest outputs have no nonlinear term involving x_j. The coefficient of the full product of the other j−1 pivot variables is parity(H) XOR (c mod 2) for both: the added highest bit has N/2 ones, an even number for j≥3. This uses the triangular bijection on the lower pivot words. Thus one can cancel their only possible degree-(j−1) term by choosing the parity of c. At total depth k≥4, all the shorter-prefix outputs are balanced functions using at most k−1 variables, so have degree at most k−2 automatically. This gives a universal upper bound k−2 for **any** triangular binary pivot clock at minimum lookahead.

For each missing lower pivot i, the coefficient of the degree-(j−2) monomial omitting i is the parity of the same formula on the lower address subcube x_i=0. Pack these j−1 parities in one integer mask. Let P[t] be the XOR, over 0≤u<t, of the mask of lower pivot positions at which the word for u is zero. Then the threshold carry is an interval XOR P[N] XOR P[N−c]. The added lower highest bit is another interval XOR, with wrap if needed. Thus all phase tests are one scan of a dyadic period, not a new truth-table transform per phase.

In the genuine Rule 30 pivot bank, for j=4,...,20 both candidates at level j have some degree-(j−2) term at every phase of correct parity, except for j=14 and c≡59 mod 2048. Direct Boolean Möbius transforms on the four exceptional phases below N=8192 give maximum degree 11 (the four full outputs at largest depths do not all drop further; the maximum among the full list is 11). This proves the asserted table together with the universal upper bound. For any k>20 the unique Gray output with prefix 20 is the adjacent-top Gray bit at that prefix; the same scan finds no phase with its degree below 18. Hence the lower bound persists at every larger minimal spectrum.

## Exact replay

The arrays are in low-first pivot ordering. The doubled time half complements the highest two outputs and does not change their Boolean degree, so all relevant phases are tested modulo N.

~~~js
const max=20,mask=(1n<<120n)-1n,R=[1n];
for(let t=1;t<=1<<max;t++){
 const u=R[t-1]; R.push((u^((u<<1n)|(u<<2n)))&mask);
}
function valuation(x){let n=0;while(x && !(x&1n)){x>>=1n;n++;}return x?n:120;}
const A=Array.from({length:max},(_,i)=>valuation(R[1<<i]^1n));
const bit=(t,i)=>Number(R[t]>>BigInt(A[i])&1n);
for(let j=4;j<=max;j++){
 const N=1<<(j-1),P=new Uint32Array(N+1);let H=0,p=0;
 for(let u=0;u<N;u++){
  let z=0;for(let i=0;i<j-1;i++)if(!bit(u,i))z|=1<<i;
  P[u+1]=P[u]^z;if(bit(u,j-1)){H^=z;p^=1;}
 }
 const cleanHighest=[],cleanGray=[];
 for(let c=p;c<N;c+=2){
  const top=H^P[N]^P[N-c], l=N/2-c;
  const half=l>=0 ? P[l+N/2]^P[l] : P[N]^P[N+l]^P[l+N/2];
  if(!top)cleanHighest.push(c);
  if(!(top^half))cleanGray.push(c);
 }
 const want=j===14?"59,2107,4155,6203":"";
 if(String(cleanHighest)!==want||String(cleanGray)!==want)throw Error(j);
 if(j===14){
  const Inv=new Uint16Array(2*N);
  for(let t=0;t<2*N;t++){
   let v=0;for(let i=0;i<j;i++)v|=bit(t,i)<<i;Inv[v]=t;
  }
  const pop=x=>x.toString(2).replaceAll("0","").length;
  for(const c of cleanHighest){
   let best=0;
   for(let i=0;i<j;i++){
    const m=i===j-1?1<<i:3<<i;
    const f=Uint8Array.from(Inv,t=>pop(((t+c)&(2*N-1))&m)%2);
    for(let a=0;a<j;a++)for(let x=0;x<2*N;x++)
      if(x>>a&1)f[x]^=f[x^(1<<a)];
    for(let x=0;x<2*N;x++)if(f[x])best=Math.max(best,pop(x));
   }
   if(best!==11)throw Error(c);
  }
 }
}
~~~
