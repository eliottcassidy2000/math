# Rule 150: all translated lengths, with both endpoint clock states kept

Extend [Gauss's sliding dyadic windows](https://github.com/eliottcassidy2000/math/blob/800a138481ce45265cda281ea7036a9f09386e9f/research/gauss-rule150-exact-center-discrepancy.md) and [Euler's all aligned lengths](https://github.com/eliottcassidy2000/math/blob/135166e1ffacaab94213983758ae49623a918a63/research/rule150-all-aligned-window-lengths-exact-discrepancy.md). For a fixed finite seed, the exact extrema for **any requested time-window length and all integer starting times** can be computed in O(M+log(2+H)) arithmetic operations after the standard length-M block tables are given. Here H is the requested length and M is the seed's dyadic block size. A fixed starting residue modulo M has an exact union of at most four arithmetic progressions of discrepancies.

## The four-state integer carry law

Let g(q)=v₂(q+1) mod 2, Z(q)=Σ_i (−1)^i bit_i(q), and D_L(q)=Z(q+L)−Z(q). Keep both g(q),g(q+L). For each ordered pair of values, the possible D_L are either empty or one full lattice interval of step 3.

To compute these four intervals write q=2v+s with s∈{0,1}, t=(L+s) mod 2, m=floor((L+s)/2). A smaller state (a,b,D) at length m transports to
`(s(1−a),t(1−b),t−s−D)`.
At L=0 the states 00 and 11 have displacement 0; at L=1 the states 00 and 01 have displacement +1 and state 10 has displacement −2. All other base states are empty. Keep minima and maxima for each output; at most two adjacent subproblem lengths occur at each level.

**Why extrema suffice.** With only one endpoint clock fixed, consecutive allowed starts are 1 or 2 apart for clock 0, and 2 or 4 apart for clock 1: all even q have clock 0, and all q≡1 mod 4 have clock 1. The possible displacement at any step h∈{1,2,4} varies by at most 3, so moving the start by such a step changes D_L by at most 3. Since D_L≡L mod 3, any singly conditioned set is a full lattice interval.

For even L, the even-start branch lands in state 00 and gives the full unconditioned smaller interval; the odd-start branch gives exactly one input pair for each output pair. For odd L, state 11 is empty and states 01 and 10 each come from one singly conditioned interval. State 00 receives two singly conditioned intervals, one for each start parity. They touch on the lattice: choose two adjacent starting points of opposite parity with both endpoint clocks 0. The two odd points involved differ by L−1 or L+1; choose the option divisible by 4. Odd points with clock 0 have the form 4v+3 with g(v)=0. Two clock-zero v's at any prescribed integer separation exist (use both even if the separation is even; if it is odd, take the odd one congruent to 3 modulo 8). This supplies the adjacent starts. Their displacements differ by at most 3, so the two intervals cannot leave a gap. Induction proves the four-state assertion.

## Return to physical windows

Let the time H window start at Mq+r. Write r+H=ML+r'. If the endpoint clock bits are a,b, the excess in ones over the density prediction is

    −d D_L(q)/3 + P_b(r') − P_a(r) − ρ(r'−r),

where P_x(r) is the weight of the first r entries of block type x and d=P_1(M)−P_0(M). Thus each residue contributes the four explicit arithmetic progressions. Only two consecutive L values are possible across all r; compute their carry intervals once, then scan M residues. Over *all* starts the actual count attains every integer between its extreme counts: a one-time-unit slide removes one bit and adds one, changing the count by at most one. Hence the two extrema completely describe the all-start range.

For the seed {1,2,3,5}, windows of length 168 (eight times 21) give discrepancy from −3 to 6 ones, **every integer** in that range when the flash can start anywhere. Aligned starts alone give only −3,0,3,6. An unaligned length of 685 gives signed excess 2·ones−685 from −11 to 17 in steps of two. This is a finite-seed additive Rule 150 theorem, not a result on the stationary Rule 30 center.

Archive connections: [Rule 210 first-contact parity](https://github.com/eliottcassidy2000/math/commit/0958ed43dcb8373b8a8347f6c8fe849f9be16b94) suggests retaining phase at both edges; [the Fibonacci adjoint for moving Rule 30 cuts](https://github.com/eliottcassidy2000/math/blob/a47b23aa7e64b665b48b1f2cf064a0f6c3231a40/research/rule30-moving-center-cuts-fibonacci-residue-kernel.md) suggests separating a whole-block transform from incomplete ends; [the finite Gilbreath middle carry](https://github.com/eliottcassidy2000/math/blob/0bb2f0091695831cfa0d47d55f438e17812bfc09/research/gilbreath-exact-endpoint-beats-threshold-outside-eligible-palette.md) illustrates why an undistinguished boundary value must not replace a joint carried state. The lattice-interval proof is specific to this additive Rule 150 clock.

## Exact arithmetic replay

~~~js


function scan(W){
 let M=1;while(M<=W)M*=2;
 const A=[],B=[];let q=1n<<BigInt(M);
 for(let r=0;r<M;r++){
  let a=0,b=0;for(let j=1;j<=W;j++){
   a|=Number((q>>BigInt(M+j))&1n)<<(j-1);
   b|=Number((q>>BigInt(2*M-j))&1n)<<(j-1);
  }
  A.push(a);B.push(b);
  q=(q<<1n)^q^(q>>1n);
 }
 return [M,A,B];
}

const par=x=>x.toString(2).split("1").length%2^1, [M,A,B]=scan(5);
const g=q=>{let b=0;while(q&1){b^=1;q>>=1;}return b;};
const T=q=>{let d=0,u=1;while(q){d+=u*(q&1);q>>=1;u=-u;}return d;};

const memo=new Map([[0n,[[0n,0n],null,null,[0n,0n]]],[1n,[[1n,1n],[1n,1n],[-2n,-2n],null]]]);
function joint(L) {
 if(memo.has(L))return memo.get(L);
 const R=[null,null,null,null];
 for(let s=0n;s<=1n;s++){
  const H=(L+s)>>1n,t=(L+s)&1n;
  for(const [i,V] of joint(H).entries())if(V){
   const a=s?(1-(i>>1)):0,b=t?(1-(i&1)):0,k=2*a+b, low=t-s-V[1],high=t-s-V[0],U=R[k];
   R[k]=U?[low<U[0]?low:U[0],high>U[1]?high:U[1]]:[low,high];
  }
 }
 memo.set(L,R);return R;
}
function allWindows(A,B,H){
 const m=BigInt(A.length),alpha=A.reduce((x,y)=>x+BigInt(y),0n),
  d=B.reduce((s,v,i)=>s+BigInt((1-2*A[i])*v),0n), u=3n*alpha+d, factor=3n*m;
 const P=[0,1].map(g=>{const p=[0n];for(let j=0;j<A.length;j++)p.push(p.at(-1)+BigInt(A[j]^(B[j]&g)));return p;});
 let lo=null,hi=null, prog=[];
 for(let r=0;r<A.length;r++){
  const n=BigInt(r)+H,L=n/m,e=Number(n%m);
  for(const [i,V] of joint(L).entries())if(V){
   const C=factor*(P[i&1][e]-P[i>>1][r])-u*BigInt(e-r);
   const a=C-m*d*V[0],b=C-m*d*V[1],l=a<b?a:b,h=a>b?a:b;
   if(lo===null||l<lo)lo=l;if(hi===null||h>hi)hi=h;
   prog.push([r,i,l,h,3n*m*(d<0n?-d:d)]);
  }
 }
 return {lo,hi,factor,prog};
}
const fA=A.map(v=>par(v&23)),fB=B.map(v=>par(v&23));
const lens=[7,9,167,168,169,679,680,681,685,700,1001];
const expected=[[-3,5],[-3,5],[-7,13],[-6,12],[-7,13],[-9,17],[-8,16],[-9,17],[-11,17],[-10,12],[-11,9]];
const P=[0];for(let t=0;t<32768;t++)P.push(P.at(-1)+2*(fA[t%8]^(fB[t%8]&g(t>>3)))-1);
for(let k=0;k<lens.length;k++){
 const H=lens[k],o=allWindows(fA,fB,BigInt(H));
 const pair=[Number(2n*o.lo/o.factor),Number(2n*o.hi/o.factor)];
 let got=new Set();for(let t=0;t+H<P.length;t++)got.add(P[t+H]-P[t]);
 let arr=[...got].sort((a,b)=>a-b);
 if(String(pair)!==String(expected[k])||arr[0]!==pair[0]||arr.at(-1)!==pair[1]||arr.some((v,i)=>i&&v!==arr[i-1]+2))throw Error("window mismatch "+H);
}
console.log({lens,expected});
~~~
