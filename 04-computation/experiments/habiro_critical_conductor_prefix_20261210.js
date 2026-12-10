// Exact signed conductor allocations. Run with Node; no dependencies.
"use strict";
const ok=(v,t)=>{if(!v) throw Error(t);};
const pc=x=>{let q=0;for(;x;x&=x-1)q++;return q;};
let signs=0,boards=0,forests=0,larger=0,coefficients=0;
for(let r=2;r<=4;r++)for(let cnt=0;cnt<(1<<r);cnt++){
  const m=Array.from({length:r},(_,i)=>1+((cnt>>i)&1));
  let n=0;const B=m.map(k=>Array.from({length:k},()=>n++));
  if(n>6)continue;
  const C=[],pairs=[];
  for(let i=0;i<r;i++)for(let j=i+1;j<r;j++){
    const h=C.length; C.push([i,j]);
    for(const u of B[i])for(const v of B[j])pairs.push([h,u,v]);
  }
  const cols=new Int32Array(C.length), piv=new Int32Array(n);
  const rank=()=>{piv.fill(0);let c=0;for(let v of cols){while(v){const p=31-Math.clz32(v);if(!piv[p]){piv[p]=v;c++;break;}v^=piv[p];}}return c;};
  const sorted=[...Array(r).keys()].sort((i,j)=>m[i]-m[j]);
  let L=-Infinity,P=0,psum=0,plain=0;
  for(let j=0;j<r;j++){
    psum+=m[sorted[j]];plain|=1<<sorted[j];
    if(j&&j*(j+1)/2-psum>L){L=j*(j+1)/2-psum;P=plain;}
  }
  const success=Array(n+1).fill(0);
  for(let neg=0;neg<(1<<n);neg++){
    signs++;
    let O=0,D=0;
    for(let i=0;i<r;i++){let v=0;for(let u of B[i])v^=(neg>>u)&1;O|=v<<i;}
    for(let S=1;S<(1<<r);S++){
      let w=0,s=pc(S);
      if(s<2)continue;
      for(let i=0;i<r;i++)if((S>>i)&1)w+=m[i];
      D=Math.max(D,s*(s-1)/2-w+(pc(S&O)<2?1:0));
    }
    if(D<Math.max(0,L+1))success[pc(neg)]++;
    const predicted=C.length-D;
    // Literal directional reciprocity bits over all site sign masks.
    cols.fill(0);
    for(const [h,u,v] of pairs)if(((neg>>u)&(neg>>v)&1)!==0)cols[h]^=1<<v;
    let top=0;
    for(let t=0;t<(1<<pairs.length);t++){
      if(t){const p=31-Math.clz32(t&-t);const [h,u,v]=pairs[p];cols[h]^=(1<<u)|(1<<v);}
      const s=rank(); if(s>top)top=s; boards++;
    }
    ok(top===predicted,"signed allocation formula");
    // Representatives restricted to cross pairs for even colors, root edges for odd colors.
    const bank=C.map(([i,j])=>(((O>>i)&(O>>j)&1)!==0)?
      [...B[i],...B[j]].map(u=>1<<u):B[i].flatMap(u=>B[j].map(v=>(1<<u)|(1<<v))));
    function forest(h,used,span){
      if(used===predicted)return true;
      if(h===C.length||C.length-h+used<predicted)return false;
      for(const x of bank[h])if(!span.has(x)){
        const ext=new Set(span);for(const y of span)ext.add(x^y);
        if(forest(h+1,used+1,ext))return true;
      }
      return forest(h+1,used,span);
    }
    ok(forest(0,0,new Set([0])),"no rooted forest optimum");forests++;
  }
  const dp=Array.from({length:n+1},()=>[0,0,0]);
  dp[0][0]=1;let used=0;
  for(let i=0;i<r;i++){
    for(let a=used;a>=0;a--)for(let b=2;b>=0;b--){
      const t=dp[a][b];
      for(let j=1;j<=m[i];j++){
        const mult=(m[i]===2&&j===1)?2:1;
        dp[a+j][Math.min(2,b+((((P>>i)&1)!==0)?(j&1):0))]+=t*mult;
      }
    }
    used+=m[i];
  }
  for(let j=0;j<=n;j++){ok(success[j]===(L>=0?dp[j][2]:0),"fixed negative-site count");coefficients++;}
}
let state=5431;
function rnd(){state=(Math.imul(state,1664525)+1013904223)>>>0;return state;}
for(let t=0;t<2048;t++){
  const r=3+rnd()%8, m=Array.from({length:r},()=>1+(rnd()>>>20)%6);
  const f=[];
  for(let S=1;S<(1<<r);S++){
    let s=pc(S);if(s<2)continue;
    let w=0;for(let i=0;i<r;i++)if((S>>i)&1)w+=m[i];
    f.push([s*(s-1)/2-w,S]);
  }
  const L=Math.max(...f.map(p=>p[0])),crit=f.filter(p=>p[0]===L);
  for(let j=0;j<12;j++){
    const O=(rnd()>>>15)&((1<<r)-1);
    const direct=Math.max(0,...f.map(([v,S])=>v+(pc(S&O)<2?1:0)));
    let simple=0;
    if(L>=0){
      crit.sort((a,b)=>pc(a[1])-pc(b[1]));
      simple=L+(pc(crit[0][1]&O)<2?1:0);
      ok(crit.every(p=>(p[1]&crit[0][1])===crit[0][1]),"critical sets not nested");
    }
    ok(direct===simple,"critical-prefix formula");larger++;
  }
}
console.log(JSON.stringify({signs,boards,forests,larger,coefficients}));
