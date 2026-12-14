# Two separate erasure alternatives force 51 lanes when retaining the old layout

[Hadamard's upper bound and one-scenario proof](https://github.com/eliottcassidy2000/math/blob/006be071391ceb27421e0d01dfbda5f281df0b54/research/gilbreath_pascal_single_erasure_56_lanes_and_43_extension_barrier_20261214.md) gave [43,56] for insurance by extending the particular saturated 35-lane read at prime 84,047. A shared-basis argument and a different extension narrow this to **[51,54]**. The 51 bound is for one erased lane, not two. Redesigning the original layout is a different problem.

## A paired correction budget

Take a complete partition into old read fibers, with all original old reads fixed. After an erasure consider a particular compatible choice of the old fiber-parity vector. To account for t fixed new raw reads, choose a star in each fiber, with one representative as center. Each edge flips the representative and one other cell. These edges span the kernel of the old reads. The new rows are independent modulo the old rows (all are distinct rows of the invertible Pascal matrix), so their map on this kernel is onto. Select **one** basis of t images of the star edges, shared for all erasure alternatives. Let t_i be the number of these basis edges from old fiber i.

For one parity assignment, start with the representative in every odd old fiber and nothing elsewhere. The chosen basis corrects the new readings. If the correction uses n_i≤t_i edges from fiber i, their XOR toggles n_i distinct leaves and toggles the center exactly when n_i is odd. Hence the added weight is n_i+(n_i mod 2) in an even fiber or n_i−(n_i mod 2) in an odd fiber. For fixed t_i the two respective maxima are t_i+(t_i mod 2) and t_i−(t_i mod 2).

Now consider two distinct compatible old parity assignments whose sets of even fibers are disjoint. At each fiber at least one of them is odd. The two constructed completions therefore have **total** gain at most 2t over their old minima. More generally with r alternatives the total is at most r t if no fiber is even in more than half of the alternatives. These are bounds on the respective minima, not a claim that the same output tape satisfies both erased transcripts.

## Actual two alternatives and explicit upper bound

[Kaczynski's two loss columns](https://github.com/eliottcassidy2000/math/blob/263e553d9a70a67610df002477dd92538afe3dfc/research/gilbreath_pascal_saturated_lane_certificates_erasures_and_nested_orders_20261214.md) at 40 and 248 each have weight 16, with disjoint supports (their joint XOR has weight 32). In alternative A erase 40 only and flip that missing bit; in B erase 248 only and flip that missing bit. Each leaves an old minimum of 19, and the 16 even fibers of the two alternatives are disjoint. A fixed append bank must bring both floors from 19 to at least 35. Thus 32≤2t, or at least 16 new reads, hence 51 in all. This comparison uses the same fixed extra bank. It does not force 16 adaptive repairs chosen *after* seeing which lane was erased.

For an upper bound, keep the 35 lanes and add the explicit 19 lanes
`360, 232, 8, 10, 72, 297, 9, 73, 105, 361, 76, 108, 362, 376, 378, 74, 78, 236, 121`.
The final set is meet-closed. With all reads the minimum weight is 41; with any one of the 54 reads lost the minimum is at least 35, and 35 is attained. This is 864 raw label bits. It is a witness, not a claim that 54 is optimal. The checks below regenerate the prime chart and run triangular inversion for all 54 erasures. The finite statement is an observation budget on the 84,047 prefix; neither the prime constraints on unseen labels nor a uniform Gilbreath bound is used.

```js

const N=8192,L=512,B=8,h=N/L-1,p=[],s=new Uint8Array(110000);
for(let x=2;p.length<N+3;x++)if(!s[x]){p.push(x);for(let j=x*x;j<s.length;j+=x)s[j]=1;}
const b=p.map(x=>((x-1)>>1)&1),lane=new Uint8Array(L);
for(let v=0;v<L;v++) for(let q=h;;q=(q-1)&h){lane[v]^=b[N-q*L-v];if(q===0)break;}
let row=lane.slice();for(let j=1;j<L;j*=2) for(let u=0;u<L;u++)if(u&j)row[u]^=row[u^j];


const S=40,T=208,Q=[40,56,104,120,168,184,248,41,57,185,249,42,58,106,122,170,186,250,187,251,252,253,254,255,296,312,504,313,505,506,507,508,509,510,511], need=35;

const sub=(a,b)=>(a&b)===a;
function cert(J){
 const A=[...J].sort((a,b)=>a-b),n=A.length,req=A.map((a,i)=>{let v=0n;for(let j=0;j<i;j++)if(sub(A[j],a))v|=1n<<BigInt(j);return v;});
 const parity=(x)=>{let t=0;for(;x;x&=x-1n)t^=1;return t;};
 const weight=(x)=>{let t=0;for(;x;x&=x-1n)t++;return t;};
 let v=0n;
 for(let i=0;i<n;i++)if(lane[A[i]]^parity(v&req[i]))v|=1n<<BigInt(i);
 const w=weight(v),cols=[];
 for(let j=0;j<n;j++){let a=1n<<BigInt(j);for(let i=j+1;i<n;i++)if(parity(a&req[i]))a|=1n<<BigInt(i);cols.push(Math.min(w,weight(v^a)));}
 const mn=Math.min(...cols),loss=cols.reduce((x,t)=>x+Math.max(0,35-t)**2,0);return {mn,w,loss};
}

const t=[360,232,8,10,72,297,9,73,105,361,76,108,362,376,378,74,78,236,121];
const A=[...Q,...t],AJ=new Set(A);
if(p[N]!==84047||AJ.size!==54||!A.every(x=>A.every(y=>AJ.has(x&y))))throw Error("shape");
let witness=cert(A);
if(witness.mn!==35||witness.w!==41)throw Error("floor");
function inverseCol(e){
 const j=Q.slice().sort((a,b)=>a-b),r=new Set();
 for(const u of j){let z=+(u===e);for(const v of r)if(sub(v,u))z^=1;if(z)r.add(u);}
 return r;
}
const E=inverseCol(40),F=inverseCol(248);
if(E.size!==16||F.size!==16||[...E].some(e=>F.has(e)))throw Error("disjoint losses");
let checks=0;
for(let t=0;t<=128;t++)for(let n=0;n<=t;n++)for(let a=0;a<=1;a++)for(let b=0;b<=1;b++)if(a+b>=1){
 const gain=(v,c)=>v+((v%2)?1-2*c:0);
 if(gain(t,a)+gain(n,b)>2*t)throw Error("paired bound");checks++;
}
console.log({witness,E:[...E],F:[...F],checks});
```
