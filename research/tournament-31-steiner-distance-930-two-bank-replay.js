// Integer switching-distance certificate for both public 31-label banks.
const packing=[[[0,1,3],[0,4,12],[0,5,14],[0,6,16],[0,7,18]],[[0,1,5],[0,2,10],[0,3,14],[0,6,18],[0,7,16]],[[0,1,7],[0,2,11],[0,3,15],[0,4,14],[0,5,13]],[[0,1,9],[0,2,5],[0,4,15],[0,6,19],[0,7,17]],[[0,1,11],[0,2,7],[0,3,19],[0,4,13],[0,6,14]],[[0,1,12],[0,2,6],[0,3,13],[0,5,22],[0,7,15]],[[0,1,13],[0,2,22],[0,3,7],[0,5,15],[0,6,23]],[[0,1,14],[0,2,23],[0,3,9],[0,4,20],[0,5,12]],[[0,1,15],[0,2,9],[0,3,21],[0,4,23],[0,5,11]],[[0,1,17],[0,2,27],[0,3,8],[0,7,20],[0,9,19]],[[0,1,21],[0,2,14],[0,3,27],[0,5,23],[0,6,15]],[[0,1,23],[0,2,15],[0,3,20],[0,4,10],[0,5,24]],[[0,1,25],[0,2,19],[0,3,11],[0,4,22],[0,5,21]],[[0,1,27],[0,2,18],[0,3,25],[0,7,21],[0,8,19]],[[0,1,29],[0,4,17],[0,5,25],[0,7,23],[0,9,21]],[[0,1,18],[0,2,28],[0,4,25],[0,7,22],[0,8,20]],[[0,1,19],[0,2,26],[0,3,23],[0,4,21],[0,6,22]],[[0,1,20],[0,2,24],[0,3,26],[0,4,18],[0,6,21]],[[0,1,4],[0,2,12],[0,5,16],[0,6,13],[0,8,17]],[[0,1,6],[0,2,13],[0,3,10],[0,4,16],[0,8,22]],[[0,1,8],[0,2,21],[0,3,16],[0,4,9],[0,6,17]],[[0,1,10],[0,2,8],[0,3,18],[0,4,11],[0,5,17]],[[0,1,26],[0,2,16],[0,3,12],[0,4,24],[0,8,18]]];
const N=31, bit=x=>1<<x, id=(a,b)=>Math.min(a,b)*N+Math.max(a,b);
const key=xs=>[...xs].sort((a,b)=>a-b).reduce((z,x)=>z*N+x,0);
const develop=sheet=>sheet.flatMap(T=>Array.from({length:N},(_,a)=>T.map(x=>(x+a)%N)));
function certify(sheets) {
  const gone=new Set();
  for(let q=1;q<=sheets.length;q++){
    for(const T of sheets[q-1])gone.add(key(T));
    if(q<11)continue;
    const d=29-q, A=[], X=[], rows=[], masks=[];
    for(let i=1;i<N;i++)for(let j=i+1;j<N;j++) {
      (gone.has(key([0,i,j]))?A:X).push(id(i,j));
      for(let k=j+1;k<N;k++)if(!gone.has(key([i,j,k]))) {
        rows.push([id(i,j),id(i,k),id(j,k)]);
        masks.push(bit(i)|bit(j)|bit(k));
      }
    }
    function check(clean,extra=-1) {
      const S=new Set(A); if(extra>=0)S.add(extra);
      const R0=extra<0?rows:[...rows,[extra]];
      for(;;){
        if(S.size<=d||(extra>=0&&!S.has(extra)))return true;
        const R=R0.map(r=>r.filter(e=>S.has(e)));
        const forced=R.filter((r,i)=>r.length===1&&(masks[i]&clean)).map(r=>r[0]);
        if(forced.length){for(const e of forced)S.delete(e);continue;}
        const P=new Map(), W=new Map();
        for(const r of R)if(r.length===1)P.set(r[0],(P.get(r[0])??0)+1);
        const lower=[...S].filter(e=>e!==extra).map(e=>P.get(e)??0)
          .sort((a,b)=>a-b).slice(0,d+1-(extra>=0?1:0)).reduce((a,b)=>a+b,0)
          +(P.get(extra)??0);
        if(lower>=d)return true;
        for(const r of R)for(const e of r)
          if(r.every(f=>f===e||P.has(f)))W.set(e,(W.get(e)??0)+1);
        const zero=[...S].filter(e=>(W.get(e)??0)>=d);
        if(!zero.length)return false;
        for(const e of zero)S.delete(e);
      }
    }
    const choose=(a,b)=>b===2?a*(a-1)/2:a*(a-1)*(a-2)/6;
    let stamp='';
    if(q<=18){
      if(![ -1,...(3*(d-1)>=N?X:[]) ].every(e=>check(0,e)))throw Error('one anchor '+q);
    }else if(q===19){
      for(let i=1;i<=15;i++)if(!check(bit(i)))throw Error('two anchors '+i);
    }else if(q===20||q===21){
      let bad=0;
      for(let i=1;i<N;i++)for(let j=i+1;j<N;j++)if(!check(bit(i)|bit(j)))bad++;
      if(bad>=choose(N-3*(d-1)-1,2))throw Error('too many bad pairs');
      stamp='bad pairs '+bad;
    }else{
      const good=new Set();let bad=0;
      for(let i=1;i<N;i++)for(let j=i+1;j<N;j++)for(let k=j+1;k<N;k++)
        if(check(bit(i)|bit(j)|bit(k)))good.add(key([i,j,k]));else bad++;
      stamp='bad triples '+bad;
      if(q===22){
        if(bad>=choose(N-3*(d-1)-1,3))throw Error('too many bad triples');
      }else if(q===23){
        function excludes(T){return T.some(a=>good.has(key(T.filter(x=>x!==a).map(x=>(x+N-a)%N))));}
        const H=new Int32Array(N*N*N);
        for(let i=0;i<N;i++)for(let j=i+1;j<N;j++)for(let k=j+1;k<N;k++)for(let l=k+1;l<N;l++)
          if(excludes([i,j,k,l]))H[(i*N+j)*N+k]|=bit(l);
        let nodes=0;
        function pop(m){let n=0;for(;m;m&=m-1)n++;return n;}
        function can(C,M){
          nodes++;
          const goal=N-3*(d-1);
          if(C.length>=goal)return true;
          while(C.length+pop(M)>=goal){
            const z=M&-M, v=31-Math.clz32(z);M^=z;let next=M;
            for(let i=0;i<C.length;i++)for(let j=i+1;j<C.length;j++)
              next&=~H[(C[i]*N+C[j])*N+v];
            if(can([...C,v],next))return true;
          }return false;
        }
        if(can([0],0x7ffffffe))throw Error('large clean set survives');
        stamp+='; search nodes '+nodes;
      }else throw Error('prefix not studied');
    }
    console.log({q,d,reads:4495-155*q,stamp});
  }
}
console.log("Hadamard's 23-sheet bank");
certify(packing.map(develop));
{
const n=31;
function times(a,b){let c=0;for(;b;b>>=1){if(b&1)c^=a;a<<=1;if(a&32)a^=37;}return c;}
function pow(a,e){let b=1;for(;e;e>>=1){if(e&1)b=times(a,b);a=times(a,a);}return b;}
const log=[];
for(let i=0;i<n;i++)log[pow(2,i)]=i;
const power=[1,3,5,7,11,15].map(e=>{
  const T=[];
  for(let x=1;x<=31;x++)for(let y=x+1;y<=31;y++)if((x^y)>y)
    T.push([x,y,x^y].map(z=>e*log[z]%n));
  return T;
});
const starts=[[[0,1,3],[0,5,15],[0,8,17],[0,4,11],[0,6,18]],[[0,1,4],[0,8,22],[0,2,12],[0,5,16],[0,6,13]],[[0,1,6],[0,4,12],[0,2,11],[0,7,17],[0,3,16]],[[0,1,8],[0,2,21],[0,3,18],[0,4,9],[0,6,17]],[[0,1,26],[0,8,18],[0,4,24],[0,3,12],[0,2,16]]];
const more=starts.map(S=>S.flatMap(t=>Array.from({length:n},(_,i)=>t.map(x=>(x+i)%n))));
const all=new Set();
for(const T of [...power,...more]){
  const pairs=new Map();
  if(T.length!==155)throw Error("size");
  for(const t of T){
    t.sort((a,b)=>a-b);
    const a=t.join(",");
    if(all.has(a))throw Error("overlap "+a);
    all.add(a);
    for(let u=0;u<3;u++)for(let v=u+1;v<3;v++){
      const p=t[u]+","+t[v];
      pairs.set(p,1+(pairs.get(p)??0));
    }
  }
  if(pairs.size!==465||[...pairs.values()].some(x=>x!==1))throw Error("pair index");
}
if(all.size!==1705)throw Error("union");
console.log("Six power sheets plus five cyclic sheets");
certify([...power,...more]);
}

{
  // Upper bound for the number of cyclic sheets, independent of both packs.
  const n=31,d=a=>Math.min(a,31-a), signatures=new Map();
  function canon(a,b) {
    const T=[0,a,b];
    return Math.min(...T.map(z=>T.filter(x=>x!==z).map(x=>(x-z+31)%31)
      .sort((u,v)=>u-v)).map(([x,y])=>31*x+y));
  }
  for(let a=1;a<n;a++)for(let b=a+1;b<n;b++){
    if(canon(a,b)!==31*a+b)continue;
    const K=[d(a),d(b),d(b-a)];
    if(new Set(K).size!==3)continue;
    const mask=K.reduce((s,i)=>s|1<<(i-1),0);
    signatures.set(mask,(signatures.get(mask)??0)+1);
  }
  if(signatures.size!==65||[...signatures.values()].some(x=>x!==2))
    throw Error("cyclic signature profile");
  const masks=[...signatures.keys()], rows=[];
  function generate(mask,L){
    if(mask===32767){rows.push(L);return;}
    let j=0;while(mask>>j&1)j++;
    for(let i=0;i<masks.length;i++)
      if((masks[i]>>j&1)&&!(mask&masks[i]))generate(mask|masks[i],[...L,i]);
  }
  generate(0,[]);
  if(rows.length!==64)throw Error("cyclic sheet shapes");
  const cover=masks.map((_,i)=>rows.filter(row=>row.includes(i)));
  const left=masks.map(()=>2);let nodes=0;
  function pack(){
    nodes++;
    let choices;
    for(let i=0;i<left.length;i++)if(left[i]){
      const R=cover[i].filter(row=>row.every(j=>left[j]>0));
      if(!R.length)return false;
      if(!choices||R.length<choices.length)choices=R;
    }
    if(!choices)return true;
    for(const R of choices){
      for(const j of R)left[j]--;
      if(pack())return true;
      for(const j of R)left[j]++;
    }
    return false;
  }
  if(pack())throw Error("26 cyclic sheets exist");
  console.log({cyclicCandidates:130,shapeTypes:64,upperBoundCyclicSheets:24,searchNodes:nodes});
}
