# Three five-read Gilbreath witnesses, with full reset at row 64

The [five-source-read result](https://github.com/eliottcassidy2000/math/blob/96f056de8d0ea7c2cbd7186706ca9fc29fc19/research/gilbreath-five-source-reads-with-two-sided-shared-diamonds.md) can use a different fourth gap, and can finish by an exact binary reset rather than checking every late wall separately. On the same 8,192-gap measured panel, use the anchor prime **2969** and zero-based exact half-gap reads

    index     152  203  373  1195
    half-gap   10    9   11    11

Index 373 can also be replaced by **365 (half-gap 13)** or **366 (half-gap 9)**. Each bank is checked independently below and reaches the same reset. The upper bound is five exact source reads, not an optimum. The certificate still assumes supplied mod-8 colors (only rows 0 through 64 are needed), the source cap 36, and the positive source condition. This does not claim wall-color omission or prove the infinite conjecture.

## Couple the anchored sum to exact noninterval gates

At each cell keep a mask of allowed quotient values j in x=c+8j. Initially these are the given residue class under the cap, with 0 excluded at the source and the four specified half-gaps fixed. At each shallow gate enumerate both integer parents, check the child's actual absolute difference against its domain, and intersect the supports projected onto all three positions. The anchor imposes one exact quotient sum. Compute prefix and suffix reachable-sum sets by Boolean convolution, not just lower and upper bounds. A source value k survives the anchor precisely if the other unread and fixed domains can together supply the required residual. Alternate the gate-queue closure with this exact anchor projection on the first 16 rows until neither can delete a value. Both operations retain every realization, hence the actual measured fold. This uses the holes highlighted in the [residue support census](https://github.com/eliottcassidy2000/math/blob/ab10d51f39be31425a4caa65422a2c5d9d3b83a3/research/euler-gilbreath-positive-closure-residue-holes.md), not their interval hull.

The resulting source supports lie inside the successful source-cap envelope of the [21-read bank](https://github.com/eliottcassidy2000/math/blob/e5d2adc9b30ea201f746dcdae3043a69c1265cd4/research/gilbreath-21-read-certificate-shared-diamonds-and-one-anchor.md). That is a comparison check only; the direct certificate does not feed the extra sixteen gaps into the propagated supports. Pass the actual source masks from the new closure to the five-level literal-cone observer. It certifies every earlier wall and all cells in row 64 as binary. From there taking an absolute difference of two binary integers is XOR, so all later walls are automatically at most one.

## Standalone replay

The known tape is generated to supply the measured colors and the five paid reads. The old 21-read envelope is computed only for the diagnostic source comparison. In the replay the final forward check uses the 16-row closure output as its source mask.

~~~js
const K=8192,p=[],sv=new Uint8Array(85000);
for(let v=2;p.length<K+2;v++)if(!sv[v]){p.push(v);for(let j=v*v;j<sv.length;j+=v)sv[j]=1;}
const a=Int16Array.from(p.slice(2).map((v,i)=>(v-p[i+1])/2));
const H=Math.max(...a), rows=[Uint8Array.from(a,x=>x&7)], ar=a.slice(), U=[];
for(let t=1;t<=64;t++){let r=new Uint8Array(K-t);for(let i=0;i<r.length;i++){ar[i]=Math.abs(ar[i]-ar[i+1]);r[i]=ar[i]&7;}rows.push(r);}
const base=Uint8Array.from(a,x=>x%8||8),q=Uint8Array.from(a,(x,i)=>(x-base[i])/8), cap=Uint8Array.from(base,x=>Math.floor((H-x)/8));
function caps(A,B){
 let r=Uint8Array.from(a,(x,i)=>B.has(i)?x:base[i]+8*cap[i]);
 let l=0;
 for(let j of A){
  let E=0;for(let i=l;i<j;i++)if(!B.has(i))E+=q[i];
  for(let i=l;i<j;i++)if(!B.has(i))r[i]=base[i]+8*Math.min(cap[i],E);
  l=j;
 }
 return r;
}

const bank=[97,152,178,187,203,215,219,257,261,272,291,295,324,325,342,365,366,373,414,1195];
const B=caps([426],new Set(bank));
const V=Array.from({length:32},(_,m)=>[0,1,2,3,4].filter(j=>(m>>j)&1)),E=((p[427]-p[1])/2-rows[0].slice(0,426).reduce((s,x)=>s+x,0))/8;
function check(D,keep,anchor=true,returnMask=false){
 const Q=rows.slice(0,D+1).map((r,t)=>Uint8Array.from(r,(c,i)=>!t&&keep.has(i)?1<<(a[i]>>3):(1<<(((36-c)>>3)+1))-(!t&&c===0?2:1)));
 const st=new Uint8Array((D+1)*K),qu=new Int32Array(st.length+1);let h=0,z=0,dirty=anchor;
 function add(t,i){if(t<1||t>D||i<0||i>=K-t)return;const k=t*K+i;if(!st[k]){st[k]=1;qu[z]=k;z=(z+1)%qu.length;}}
 function change(t,i,m){if(!m)throw Error("empty");if(Q[t][i]===m)return;
 Q[t][i]=m;add(t,i);add(t+1,i-1);add(t+1,i);if(anchor&&!t&&i<426)dirty=true;}
 for(let t=1;t<=D;t++)for(let i=0;i<K-t;i++)add(t,i);
 while(h!==z||dirty){
  while(h!==z){
   const id=qu[h];h=(h+1)%qu.length;st[id]=0;
   const t=id>>13,i=id&(K-1),Q0=Q[t-1],C0=rows[t-1],l=C0[i],r=C0[i+1],c=rows[t][i],cm=Q[t][i];let a=0,b=0,w=0;
   for(const x of V[Q0[i]])for(const y of V[Q0[i+1]]){
    const v=Math.abs(8*(x-y)+l-r),m=1<<(v>>3);
    if((v&7)===c&&cm&m){a|=1<<x;b|=1<<y;w|=m;}
   }
   change(t-1,i,a);change(t-1,i+1,b);change(t,i,w);
  }
  if(dirty){
   dirty=false;const n=426,X=Q[0],P=[1n],S=[1n],clip=(1n<<BigInt(E+1))-1n;
   const f=(a,m)=>V[m].reduce((s,j)=>s|(a<<BigInt(j)),0n)&clip;
   for(let i=0;i<n;i++){P.push(f(P[i],X[i]));S.push(f(S[i],X[n-1-i]));}
   for(let i=0;i<n;i++){
    let m=0;for(const k of V[X[i]])for(let j=0;j<=E-k;j++)if((P[i]>>BigInt(j)&1n)&&(S[n-1-i]>>BigInt(E-k-j)&1n)){m|=1<<k;break;}
    change(0,i,m);
   }
  }
 }
 const fail=[];
 for(let i=0;i<K;i++){
  if(!(Q[0][i]&(1<<(a[i]>>3))))throw Error("truth");
  if((a[i]&7)+8*(31-Math.clz32(Q[0][i]))>B[i])fail.push(i);
 }
 return returnMask?Q[0]:fail;
}
const vals=Array.from({length:8},(_,c)=>Array.from({length:32},(_,m)=>[0,1,2,3,4].filter(i=>(m>>i)&1).map(i=>8*i+c)));
function run(depth,initial){
 const Q=[initial];const sz=depth+1,edge=new Uint8Array(sz*sz);
 function gate(t,i){
  const c=rows[t][i],prev=Q[t-1],r=rows[t-1],a=vals[r[i]][prev[i]],b=vals[r[i+1]][prev[i+1]];
  let out=0;
  for(const x of a)for(const y of b){const z=Math.abs(x-y);if((z&7)===c)out|=1<<(z>>3);}
  const d=Math.min(depth,t);
  if(d<=1||!(out&(out-1)))return out;
  const s=t-d;let m=0;
  function go(j){
   const at=i+j;
   for(const x of vals[rows[s][at]][Q[s][at]]){
    let v=x,valid=true;edge[j*sz]=v;
    for(let k=1;k<=j;k++){
     v=Math.abs(v-edge[(j-1)*sz+k-1]);const l=at-k;
     if(k<d&&((v&7)!==rows[s+k][l]||!(Q[s+k][l]&(1<<(v>>3))))){valid=false;break;}
     edge[j*sz+k]=v;
    }
    if(!valid)continue;
    if(j===d){if((v&7)===c){m|=1<<(v>>3);if(m===out)return true;}}
    else if(go(j+1))return true;
   }
   return false;
  }
  go(0);return m;
 }
 for(let t=1;t<K;t++){
  let up=0;const v=new Uint8Array(K-t);
  for(let i=0;i<v.length;i++){
   const q=gate(t,i);if(!q)throw Error("empty");
   if(i===0&&(q!==1||rows[t][0]>1))return {bad:t};
   v[i]=q;up=Math.max(up,rows[t][i]+8*(31-Math.clz32(q)));
  }
  Q.push(v);
  if(up<=1)return {reset:t};
 }
 return {reset:-1};
}

if(p[427]!==2969)throw Error("wrong anchor");
for(const j of [365,366,373]){
 const keep=new Set([152,203,j,1195]);
 if(check(16,keep).length)throw Error("source domination");
 const out=run(5,check(16,keep,true,true));
 if(out.reset!==64)throw Error(JSON.stringify(out));
}

~~~

Archive lenses: [source positivity before propagation](https://github.com/eliottcassidy2000/math/blob/4d29655a078637805eb4ca12fd3144eeae93c32c/research/gauss-gilbreath-positive-source-closure-73-reads.md) fixes the residue-zero baseline; [Witt grid jet gates](https://github.com/eliottcassidy2000/math/blob/45006b6184a5f6354feadb98c27a573563b65b0c/research/witt-grid-dyadic-jet-rank-all-depths.md) keep the same named intermediate through projection; [deep wall-free cone replay](https://github.com/eliottcassidy2000/math/blob/fa69f378c6d54ffe44aaca4eebd34a3ea426ae62/research/gilbreath-wall-free-variable-depth-supports.md) motivates the shared-edge final certification, though in the present five-read model measured wall colors are available. These are separate resources and are not conflated.
