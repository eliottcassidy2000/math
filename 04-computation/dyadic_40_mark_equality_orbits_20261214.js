// Exact replay for the 40-mark equality cases on PG(3,2).
// Line weights: 0=omitted, 1=one physical mark, 2=both complements.
const assert = require("node:assert/strict");
const points = Array.from({length: 15}, (_, i) => i+1), lines = [];
for (const a of points) for (const b of points) if (a<b && b<(a^b)) lines.push([a,b,a^b]);
const incid = points.map(p=>lines.map((L,i)=>L.includes(p)?i:-1).filter(i=>i>=0));
const rev = lines.map((L,j)=>L.map(p=>[p-1,incid[p-1].indexOf(j)]));
function patterns(p) {
  const dir=incid[p-1].map(i=>lines[i].find(x=>x!==p));
  const locate=x=>dir.findIndex(y=>x===y || x===(y^p));
  const out=[];
  for(let a=0;a<7;a++){const v=Array(7).fill(1);v[a]=2;out.push(v);}
  for(let a=0;a<7;a++)for(let b=a+1;b<7;b++){
    const v=Array(7).fill(1); v[a]=v[b]=2;v[locate(dir[a]^dir[b])]=0;out.push(v);
    const c=locate(dir[a]^dir[b]);
    if(c>b){const w=Array(7).fill(2);w[a]=w[b]=w[c]=0;out.push(w);}
  }
  assert.equal(out.length,35);
  return out;
}
let nodes=0;
const byProfile=new Map();
function visit(dom){
  nodes++;
  for(let changed=true;changed;){
    changed=false;
    for(const trip of rev){
      let mask=7;
      for(const [p,i] of trip){let here=0;for(const v of dom[p])here|=1<<v[i];mask&=here;}
      if(!mask)return;
      for(const [p,i] of trip){const old=dom[p], next=old.filter(v=>mask&(1<<v[i]));
        if(next.length!==old.length){dom[p]=next;changed=true;}
      }
    }
  }
  let best=-1;
  for(let p=0;p<15;p++)if(dom[p].length>1 && (best<0||dom[p].length<dom[best].length))best=p;
  if(best>=0){for(const v of dom[best]){const copy=dom.slice();copy[best]=[v];visit(copy);}return;}
  const v=rev.map(([[p,i]])=>dom[p][0][i]);
  assert.equal(v.reduce((a,b)=>a+b,0),40);
  // Verify pencil constraint independently from profile generation.
  for(const p of points) {
    const at=incid[p-1], dir=at.map(i=>lines[i].find(x=>x!==p));
    for(let a=0;a<7;a++)for(let b=a+1;b<7;b++){
      const x=dir[a]^dir[b], c=dir.findIndex(y=>x===y||x===(y^p));
      assert(v[at[a]]+v[at[b]]+v[at[c]]<=4);
    }
  }
  const profile=[0,0,0,0,0];
  for(const [a] of dom)profile[a.filter(x=>x===2).length]++;
  const k=[profile[1],profile[2],profile[4]].join(",");
  const words=byProfile.get(k)||new Set();const word=v.join("");assert(!words.has(word));
  words.add(word);byProfile.set(k,words);
}
visit(points.map(patterns));
const index=new Map(lines.map((t,j)=>[t.join(","),j])), generators=[];
for(let i=0;i<4;i++)for(let j=0;j<4;j++)if(i!==j){
  generators.push(lines.map(L=>index.get(L.map(x=>x^(((x>>j)&1)<<i)).sort((a,b)=>a-b).join(","))));
}
let total=0, physical=0n;
const expected={"15,0,0":56,"12,3,0":210,"8,6,1":105,"0,15,0":168,"0,12,3":210,"0,0,15":28};
for(const [prof,words] of byProfile){
  const initial=words.values().next().value, orbit=new Set([initial]), queue=[initial];
  for(let i=0;i<queue.length;i++)for(const p of generators){
    const v=Array(35);for(let j=0;j<35;j++)v[p[j]]=queue[i][j]; const w=v.join("");
    assert(words.has(w));if(!orbit.has(w)){orbit.add(w);queue.push(w);}
  }
  assert.equal(orbit.size,words.size);
  assert.equal(words.size,expected[prof]);
  const ones=Array.from(initial).filter(x=>x==="1").length;
  physical+=BigInt(words.size)*(1n<<BigInt(ones));total+=words.size;
  console.log(prof, words.size, "doubled", (40-ones)/2);
}
assert.equal(byProfile.size,6);
assert.equal(total,777);
console.log({total,nodes,physical:physical.toString()});
