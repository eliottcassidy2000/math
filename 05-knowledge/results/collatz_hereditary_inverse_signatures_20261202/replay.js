const assert=(b)=>{if(!b)throw Error("failed");};
function children(x){
  const out=[];
  for(let a=1;a<=6;a++){
    const n=2**a*x-1;
    if(n%3===0&&n%9!==0)out[(n/3)%3-1]=[a,n/3];
  }
  assert(out.length===2&&out[0]&&out[1]); return out;
}
function add(map,k){map.set(k,(map.get(k)||0)+1);}
let poly=[1];
for(let r=1;r<=6;r++){
  const m=3**(r+1), sigs=new Set(), words=new Map(), costs=new Map(), next=Array(poly.length+6).fill(0);
  for(let j=0;j<poly.length;j++)for(let a=1;a<=6;a++)next[j+a]+=poly[j];
  poly=next;
  function visit(x,d,w,s,signature){
    if(!d){add(words,w);add(costs,s);return;}
    const modulus=3**d;
    for(const [a,y] of children(x)){signature.push(a);visit(y%modulus,d-1,w+a,s+a,signature);}
  }
  for(let x=1;x<m;x++)if(x%3){
    assert(x%3=== (x+m)%3);
    const s=[],t=[];
    visit(x,r,"",0,s);
    // A separate compact recursion compares representatives without recounting samples.
    function signed(v,d){return d?children(v).map(([a,y])=>a+signed(y%3**d,d-1)).join(""):"";}
    const k=s.join("");
    assert(k===signed(x+m,r));assert(!sigs.has(k));sigs.add(k);
  }
  assert(sigs.size===2*3**r&&words.size===6**r);
  assert([...words.values()].every(v=>v===2));
  for(let s=0;s<poly.length;s++)assert((costs.get(s)||0)===2*poly[s]);
  console.log(r,sigs.size,words.size);
}
