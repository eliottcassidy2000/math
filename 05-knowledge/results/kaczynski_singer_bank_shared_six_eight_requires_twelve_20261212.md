# Preserving Shannon's Singer octad costs exactly four extra charts for the six read

Extend [Euler's folded-octad rank law](https://github.com/eliottcassidy2000/math/commit/69b8084c7e3c0cdaa8c0c7a858b7c19bdbab9b21) and the [exact eight-spoke top-read minimum](https://github.com/eliottcassidy2000/math/blob/3027808b6915715fa7acb5e7948f1b3e2a4d8d86/05-knowledge/results/hadamard_binary_eight_spoke_exact_eight_charts_20261212.md). In fixed binary XOR with zero new–new colors, if the **literal eight-chart bank** of [Shannon](https://github.com/eliottcassidy2000/math/blob/3ce49528f4f65d60768fd43bdfe934c232c4b0f8/05-knowledge/results/shannon_binary_pfaffian_eight_chart_singer_cycle_20261212.md) must be retained, then reading both the eight-volume and **any selected realizable pure six-volume** requires at least four new charts. Four extra charts suffice for the six-plane specified below. Thus the retaining-bank minimum is exactly **12** for the six/eight pair of reads. This is not a global 12 lower bound for an arbitrary shared bank, nor a claim that this twelve-chart witness also gives the two- and four-spoke reads.

## A two-plane certificate for the retaining lower bound

Write E(b)=Exp(b) for a bivector word. For any chosen subset of the octad write D for the sum of its bivectors and K for the fourth-degree part of its word sum plus E(D).

* Zero or one extra chart is checked directly over 256 subsets: when one new chart is used its bivector is forced by the degree-two part.
* With two extra charts their bivectors are a and a+D. The degree-four test is the linear equation a∧D=K. For D≠0 there are exactly 56 feasible subsets: the duads and their complementary hexads. The solution is just the original duad, in either order. D=0 gives two equal charts, which cancel. The replay verifies this, without making any rank assumption about an arbitrary candidate.
* With three extra charts their sum is D. Translate those three by D to form a zero-sum triple A,B,A+B, for which grade-four cancellation reads A∧B=K. Both A and B necessarily lie in the kernel of wedge-by-K on bivectors since every bivector squares to zero in this exterior algebra. The original subset has odd size. A singleton or its complement reduces to the four-chart obstruction already used in the eight-spoke proof (complementing adds only degree eight). For each of the 56 original triples, the kernel has dimension ten; enumerate its 1024 A's and solve the linear B equation inside it. The replay gives exactly one unordered solution triple per original triple, namely its own three translated bivectors. Complementary pentads use the same K and D. Thus three new charts cannot create a new six-volume.

This enumeration uses just 28 binary coordinates per bivector, no optimization solver, and checks prescribed **decomposable** six-volume; a six-form in eight dimensions is decomposable iff its complementary 2-form is rank two.

## Literal upper witness and transport back to columns

Order the edges by increasing two-bit coordinate mask, as in the code. The four new bivector masks are
```
7608760, 79697968, 1246212, 80938036.
```
Together with the zero bivector and the first nonzero chart of the literal Singer octad their exponentials XOR to the sum of six-coordinate terms with masks 175, 235, 237, 238. This six-form is nonzero and decomposable, by the dual rank-two check. It has e_4 (coordinate mask 8) as a factor. Use e_4 as the shared nonzero first-degree mark for the twelve charts, via [Hadamard's physical lift](https://github.com/eliottcassidy2000/math/commit/665508c5df99daddeca0fb7bbaed4d3706c95f10): the odd correction vanishes on both six- and eight-volumes. The old eight bivectors are retained; if the first-degree mark of the literal columns must also be retained, conjugate the entire marked bank by an isometry of its coordinate frame or first use the allowed common-gauge lift. The retaining lower bound depends only on bivectors, so allowing varying first-degree marks does not evade it. The first six spokes can be chosen as a basis of the indicated six-plane, then extended to the full eight.

```js

const n=8,pop=x=>{let r=0;while(x){x&=x-1;r++;}return r},E=Array.from({length:256},(_,i)=>i).filter(x=>pop(x)===2),idx=new Map(E.map((x,i)=>[x,i]));
const E4=Array.from({length:256},(_,i)=>i).filter(x=>pop(x)===4),Mask4=E4.reduce((z,x)=>z|1n<<BigInt(x),0n);
const E6=Array.from({length:256},(_,i)=>i).filter(x=>pop(x)===6),Mask6=E6.reduce((z,x)=>z|1n<<BigInt(x),0n);
const U=[
[1,0,0,0,0,0,0,0],[137,58,162,200,36,224,32,60],[107,53,148,54,39,146,99,43],[243,189,60,190,167,58,227,179],[77,179,171,176,41,173,109,13],[129,174,184,194,202,254,142,238],[177,63,135,60,172,193,168,241],[9,186,108,10,84,46,16,190]
];
const T=U.map(A=>{let b=0;for(let i=0;i<n;i++)for(let j=0;j<i;j++)for(let r=0;r<n;r++)for(let s=0;s<r;s++)if(((A[i]>>r&A[j]>>s)^(A[i]>>s&A[j]>>r))&1)b^=1<<idx.get((1<<r)|(1<<s));return b});
function p(b){
 const D=new Uint8Array(256),A=Array(8).fill(0);D[0]=1;
 E.forEach((x,i)=>{if(b>>i&1){const a=x&-x,c=x^a;A[31-Math.clz32(a)]|=c;A[31-Math.clz32(c)]|=a;}});
 let z=1n;for(let s=1;s<256;s++){const v=s&-s,t=s^v,k=31-Math.clz32(v);for(let p=t&A[k];p;p&=p-1)D[s]^=D[t^(p&-p)];if(D[s])z|=1n<<BigInt(s);}
 return z;
}
function glinear(D,target){
 const V=new Map,R=new Map,K=[],e=E.filter((_,i)=>D>>i&1);
 for(let i=0;i<28;i++){
  let v=0n,r=1<<i;for(const x of e)if(!(x&E[i]))v^=1n<<BigInt(x|E[i]);
  while(v){const k=v&-v;if(!V.has(k)){V.set(k,v);R.set(k,r);break}v^=V.get(k);r^=R.get(k);}
  if(!v)K.push(r);
 }
 let s=0;while(target){const k=target&-target;if(!V.has(k))return null;target^=V.get(k);s^=R.get(k);}
 return [s,K];
}
function rk(a){let t=0,p=[];for(let v of a)while(v){let k=31-Math.clz32(v);if(p[k])v^=p[k];else{p[k]=v;t++;break;}}return t}
function is6(x){if(!x||(x&~Mask6))return false;const A=Array(8).fill(0);
 for(const u of E6)if(x>>BigInt(u)&1n){const k=u^255,i=k&-k,j=k^i;A[31-Math.clz32(i)]^=j;A[31-Math.clz32(j)]^=i;}
 return rk(A)===2;
}
const Ps=T.map(p),U8=1n<<255n;
if(Ps.reduce((a,b)=>a^b)!==U8)throw Error("original");
const sum=Array(256).fill(0n),bs=Array(256).fill(0);
for(let i=1;i<256;i++){const e=i&-i,j=31-Math.clz32(e);sum[i]=sum[i^e]^Ps[j];bs[i]=bs[i^e]^T[j];}

function wedgeByForm(K){
 const Ks=E4.filter(e=>K>>BigInt(e)&1n),P=new Map(),R=new Map(),H=[];
 for(let i=0;i<28;i++){
   let v=0n,w=1<<i;for(const x of Ks)if(!(x&E[i]))v^=1n<<BigInt(x|E[i]);
   while(v){let k=v&-v;if(!P.has(k)){P.set(k,v);R.set(k,w);break;}v^=P.get(k);w^=R.get(k);}
   if(!v)H.push(w);
 }
 return H;
}

function reach(a,K,H){
 const P=new Map,R=new Map,T=[];
 for(const h of H){let v=0n,w=h;
  for(let i=0;i<28;i++)if(a>>i&1)for(let j=0;j<28;j++)if((h>>j&1)&&!(E[i]&E[j]))v^=1n<<BigInt(E[i]|E[j]);
  while(v){const k=v&-v;if(!P.has(k)){P.set(k,v);R.set(k,w);break;}v^=P.get(k);w^=R.get(k);}
  if(!v)T.push(w);
 }
 let r=0;
 while(K){const k=K&-K;if(!P.has(k))return [];K^=P.get(k);r^=R.get(k);}
 const X=[r];for(const t of T)for(const x of X.slice())X.push(x^t);return X;
}
let feasible=0,tested=0,ways=[],opt;
for(let i=0;i<256;i++)if(pop(i)===3){
 const D=bs[i],K=(sum[i]^p(D))&Mask4,H=wedgeByForm(K),X=[0];
 for(const h of H)for(const x of X.slice())X.push(x^h);
 let cnt=0;
 for(const A of X)if(A)for(const B of reach(A,K,H)){
   const C=A^B;if(A>=B||B>=C)continue;feasible++;
   const Y=[A^D,B^D,C^D];const Z=sum[i]^Y.reduce((a,b)=>a^p(b),0n);
   if(Y.some(y=>T.includes(y)))continue;tested++;
   if(is6(Z)||is6(Z^U8)){cnt++;ways.push([is6(Z)?i:i^255,Y.map(String),(is6(Z)?Z:Z^U8).toString(16)]);}
 }
}
console.log({feasible,tested,ways:ways.slice(0,10),length:ways.length});

let pairs=0;
for(let x=0;x<256;x++){
 if(is6(sum[x]))throw Error("original gives six");
 if(pop(x)%2){if(is6(sum[x]^p(bs[x])))throw Error("one extra");continue;}
 const D=bs[x];if(!D)continue;
 const z=glinear(D,(sum[x]^p(D))&Mask4);if(!z)continue;pairs++;
 const [s,K]=z,all=[s];for(const d of K)for(const v of all.slice())all.push(v^d);
 for(const a of all)if(!T.includes(a)&&!T.includes(a^D)&&is6(sum[x]^p(a)^p(a^D)))throw Error("two extras");
}
if(pairs!==56||feasible!==56||tested||ways.length)throw Error("lower replay");
const B=[7608760,79697968,1246212,80938036];
const top6=[0,T[1],...B].map(p).reduce((a,b)=>a^b);
if(!is6(top6)||[...Array(256).keys()].filter(m=>top6>>BigInt(m)&1n).join()!=="175,235,237,238")throw Error("upper witness");
console.log({pairs,tripleSolutions:feasible,added:B,volume6:[175,235,237,238]});

```
