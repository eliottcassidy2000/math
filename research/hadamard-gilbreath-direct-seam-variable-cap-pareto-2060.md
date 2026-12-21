# Direct-seam variable-cap Gilbreath certificates with a 2,060-gap exact head

This composes three verified pieces: [Lagrange's direct stitching at a certified binary row](https://github.com/eliottcassidy2000/math/blob/82d14074ca6bd5003b799d0f4667638a9be122f4/research/lagrange-gilbreath-zero-tail-reads-and-deep-shell-marks.md), [Kaczynski's variable-cap prime witness chains](https://github.com/eliottcassidy2000/math/blob/de69cae4eed7dd0e59477987c21199fde8a5a3ad/research/gilbreath-aligned-variable-height-cap-prime-witness-cover-million.md), and [Parmenides's free initial positivity / prime-wheel shell reductions](https://github.com/eliottcassidy2000/abstract-structures/blob/53d50e8b777d4f7908ba6ca6be267370d0ca2750/abstract-concepts/gilbreath-two-free-wheel-cap-drops-and-laminar-fault-repair.md). There are no deep-shell single-mark jumps.

At prefix n with witnessed cap B, use lookdown K=floor(n/ceil(f B)). Independently replay the odd-target mark bank and each even-cap parity descent to derive a binary row at exact depth R. Recurse on a prefix of **exactly R half-gaps**, with no extra right-diagonal parity tail. The leading entry at that depth depends only on that prefix, and after it is 1 the recurrence |1-2b|=1 preserves it on the full tape because every later normalized row remains binary. Stop when K<146 and verify the exact head by ordinary integer differences. Reading a stage's actual selected bit is still required; the observed early binary row 146 generates the values but is never used as a verifier premise.

For an odd initial cap, positivity supplies the first paid stage's bound without marks. For an even initial cap, use a prime wheel to obtain the first paid stage's cap B-2. The finite wheel verifies acyclicity for gap increments 2 and 2B; the longest unit-residue path plus the small-prime head bounds the exceptional two-extreme runs. Only the first paid stage is deleted in each prefix, not an arbitrary deep reduction.

The exact count includes each right-endpoint witness in the cap chains (not the already known first witness). The raw top parity tape and correct prefix indexing are separate inputs. Four verified schedules:
```
f       Exact head   Its last prime   Its binary depth   Higher bits   Cap chain jumps
0.7    2060    17981    34    12265    120770
0.8    2894    26357    50    11085    120350
0.95    5064    49297    56    10347    119674
1    3803    35809    51    10480    119752
```
The f=1 version keeps 10480 height bits, shortens the earlier 4009-gap head to **3803**, and needs no post-reset per-endpoint tests. If earlier exact data is especially expensive, f=0.70 reduces the exact head to **2060** at the cost of a larger height bank. None of the numbers claims a uniform reset or global finite optimum.

For reproducibility, the rows below list (prefix,cap,lookdown,reset,ordinary odd-target count,[first paid target depth,its count],deleted count,wheel):
```json
[{"f":0.7,"tab":[[1048576,77,19418,738583,1311,[19418,53],53,30],[738583,77,13677,520424,1311,[13677,53],53,30],[520424,77,9637,366882,1311,[9637,53],53,30],[366882,77,6794,258839,1311,[6794,53],53,30],[258839,74,4977,179776,1206,[4989,51],51,210],[179776,74,3457,125061,1206,[3469,51],51,210],[125061,66,2660,85636,976,[2672,46],46,30],[85636,57,2140,60341,714,[2140,39],39,30],[60341,57,1508,42629,714,[1508,39],39,30],[42629,57,1065,30227,714,[1065,39],39,30],[30227,43,975,20742,420,[975,30],30,6],[20742,43,669,14323,420,[669,30],30,6],[14323,36,550,9568,290,[558,26],26,30],[9568,36,368,6455,289,[376,25],25,30],[6455,36,248,4411,289,[256,25],25,30],[4411,36,169,3065,289,[177,25],25,30],[3065,26,161,2060,150,[169,18],18,30]]},{"f":0.8,"tab":[[1048576,77,16912,643364,1615,[16912,61],61,30],[643364,77,10376,394971,1615,[10376,61],61,30],[394971,77,6370,242728,1615,[6370,61],61,30],[242728,74,4045,146235,1494,[4057,59],59,210],[146235,66,2759,88805,1168,[2771,52],52,30],[88805,57,1930,54464,882,[1930,45],45,30],[54464,57,1184,33562,882,[1184,45],45,30],[33562,56,745,20491,837,[757,44],44,30],[20491,43,585,12558,504,[585,34],34,6],[12558,36,433,7588,340,[441,28],28,30],[7588,36,261,4633,340,[269,28],28,30],[4633,36,159,2894,340,[167,29],29,30]]},{"f":0.95,"tab":[[1048576,77,14169,539143,2071,[14169,73],73,30],[539143,77,7285,277508,2071,[7285,73],73,30],[277508,74,3908,141314,1890,[3920,70],70,210],[141314,66,2243,72292,1488,[2255,62],62,30],[72292,57,1314,37206,1134,[1314,54],54,30],[37206,56,689,18991,1080,[701,53],53,30],[18991,43,463,9987,630,[463,40],40,6],[9987,36,285,5064,442,[293,34],34,30]]},{"f":1,"tab":[[1048576,77,13617,518168,2185,[13617,76],76,30],[518168,77,6729,256374,2185,[6729,76],76,30],[256374,74,3464,125309,1998,[3476,73],73,210],[125309,66,1898,61257,1584,[1910,65],65,30],[61257,57,1074,30472,1190,[1074,56],56,30],[30472,43,708,15155,672,[708,42],42,6],[15155,43,352,7665,672,[352,42],42,6],[7665,36,212,3803,459,[220,35],35,30]]}]
```

## Shell and schedule replay (JavaScript)
```js
const {run,pr,A}=new Function("\nconst P=16290089,N=1048576,S=new Uint8Array(P+1),pr=[3];for(let i=3;i*i<=P;i+=2)if(!S[i])for(let j=i*i;j<=P;j+=2*i)S[j]=1;\nconst A=new Uint8Array(N),caps=new Uint8Array(N+1),top=new Uint32Array(N>>>5);let v=3,q=0;\nfor(let p=5;p<=P;p+=2)if(!S[p]){pr.push(p);A[q]=(p-v)/2;caps[q+1]=Math.max(caps[q],A[q]);if(A[q]&1)top[q>>>5]|=1<<(q&31);q++;v=p;}if(q!==N||caps[N]!==77)throw Error();\nfunction exact(d,j){const a=A.slice(j,j+d+1);for(let l=d;l>0;l--)for(let i=0;i<l;i++)a[i]=Math.abs(a[i+1]-a[i]);return a[0];}\nfunction shell(n,K){let B=caps[n], b=top.slice(0,Math.ceil(n/32)),len=n,D=0,c=0,F=null;\n function jump(h){for(let i=1;i<=h;i*=2)if(h&i){let d=i>>>5,s=i&31;const end=Math.ceil((len-i)/32);for(let j=0;j<end;j++){let a=b[j+d],t=b[j+d+1];b[j]^=s?((a>>>s)|(t<<(32-s))):a;}len-=i;}D+=h;}\n function at(j){return (b[j>>>5]>>>(j&31))&1;}\n for(let C=B;C>1;C--){\n  if(C&1){\n   let d=D,ell=len,cc=c;const old=b.slice(0,Math.ceil(len/32));jump(K);\n   let z=-1;\n   for(let i=0;i<len;i++)if(at(i)&&z<i){z=i+K;while(z>=i){let p=(old[z>>>5]>>>(z&31))&1;\n    if(d>=146 ? p : (p && exact(d,z)<C))break;\n    z--;}\n   if(z<i)return null;\n   c++;}if(F===null)F=[D,c-cc];\n  }else{\n   let h=0,t=0;for(let k=0;k<Math.ceil(len/32);k++){let last=Math.min(32,len-32*k),w=b[k];if(last<32)w&=2**last-1;let prev=-1;while(w){let j=31-Math.clz32(w&-w);h=Math.max(h,(prev<0?t:0)+j-prev-1);prev=j;w&=w-1;}t=(prev<0?t:0)+last-prev-1;}h=Math.max(h,t);if(h>=len)return null;jump(h);\n  }\n }return [n,B,K,D,c,F];}\nfunction run(f){let n=N,c=0,T=[];while(true){let K=Math.floor(n/Math.ceil(caps[n]*f));if(K<146)break;let G=shell(n,K);if(!G||G[3]>=n)break;T.push(G);n=G[3];c+=G[4];}\nreturn {f,n,c,T};}\nreturn {shell,run,pr,A,exact};\n")();
for(const f of [0.7,0.8,0.95,1]){
 const R=run(f); let i=R.n, count=0;
 for(const [n,C] of R.T.slice().reverse())while(i<n){
  let j=i+1; while(j<n&&pr[j+1]-pr[i]<=2*C)j++;
  if(pr[j]-pr[i]>2*C)throw Error("witness chain");
  i=j; count++;
 }
 let g=1,z=A.slice(0,R.n),depth=-1;
 for(let d=0;d<=R.n;d++){
  if(g!==1)throw Error("base wall");
  if(z.slice(0,R.n-d).every(x=>x<2)){depth=d;break;}
  g=Math.abs(g-2*z[0]);
  for(let j=0;j<R.n-d-1;j++)z[j]=Math.abs(z[j+1]-z[j]);
 }
 if(depth<0)throw Error("base reset");
 console.log(f,R.n,pr[R.n],depth,count,R.T);
}
```

For the first paid target in an even-cap prefix, the wheels 30 (caps 26,36,56,66) and 210 (cap74) suffice. Construct edges among residues coprime to the wheel and verify longest path by topological sort; the resulting finite bound is below even the smallest first paid target depth in the schedule. Counts in the table subtract only those stage observations.
