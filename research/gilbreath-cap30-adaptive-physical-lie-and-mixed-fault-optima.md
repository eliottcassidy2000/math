# Exact adaptive cap-30 seam budgets with a lie and an erasure

The [physical seam masks and flagged-erasure result](gilbreath-cap30-adaptive-erasure-sharp-11-plus-s.md) give rank 11 on 2,048 possible seams. The [fixed physical budgets](littlewood-gilbreath-wheel128-seam-clean-and-one-lie-read-budgets.md) are 16 for one wrong reply, and [20](gilbreath-cap30-seam-distance-four-sharp-twenty-taps.md) for one wrong reply plus one flagged erasure. With feedback, both drop to the transcript lower bounds, while still never rereading a depth:
```
one lie:                    15
one lie + one erasure:      16
```

For the lower bound with one lie, a deterministic adaptive protocol of depth q, padded if necessary, has at least q+1 distinct transcripts per true seam (one for each lie location and one honest). Those transcript sets must be disjoint. At q=14, 2048*15>2^14. A forced first erasure in the mixed problem consumes a read without conveying information, after which the one-lie lower bound still applies.

For the matching constructions, begin by reading a marked basis of 11 depths. The first 11 nonerased replies determine a nominal seam. The true seam is either nominal, with its one lie still available, or differs by flipping precisely one reported basis coordinate, with the lie spent. XOR subsequent readings by their nominal predicted values. The remaining state consists of one possible clean candidate (nominal) and a subset of at most 11 spent candidates, or just spent candidates once the nominal prediction has contradicted a reply. A flagged erasure removes the queried depth but changes neither candidate set. This is a small search state, not a 2,048-seam arbitrary decision tree. If an erasure hits the basis stage, use a replacement basis sharing the already read prefix and then apply the corresponding lie-only subtree.

The following deterministic search and verification run after constructing `masks` in the linked flagged-erasure replay. The lie-only tree is fixed below; the mixed tree search uses a fixed seed and yields the certificate at outer iteration 16. The exhaustive checks include no lie/erasure, all positions of each fault, and all true seams. Actual binary replies are the two possible raw seam values normalized by the reference value at their named depth.

```js
const L=(()=>{
const basis=[52,34,13,116,28,118,77,119,120,78,106], tree=[126,[84,[104,[11],[108,[11],[8]]],[80,[20,[11],[4]],[54,[3],[0]]]],[114,[94,[110,[11],[10]],[87,[9],[7]]],[46,[69,[5],[6]],[14,[1],[2]]]]];
const pc0=x=>{let n=0;for(;x;x&=x-1)n++;return n;};
const reply=(x,j)=>pc0(x&masks[j])&1;
const pack=x=>basis.reduce((z,j,i)=>z|(reply(x,j)<<i),0);
const inv=Array(2048);for(let x=0;x<2048;x++){let y=pack(x);if(inv[y]!==undefined)throw Error("not basis");inv[y]=x;}
let runs=0,max=0;
for(let x=0;x<2048;x++)for(let lie=-1;lie<15;lie++){
 let b=0,step=0,used=new Set();
 const read=j=>{if(used.has(j))throw Error("reread");used.add(j);return reply(x,j) ^ +(step++===lie);};
 basis.forEach((j,i)=>b|=read(j)<<i);
 const nominal=inv[b];let v=tree;
 while(v.length===3){const [j,z,o]=v;v=(read(j)^reply(nominal,j))?o:z;}
 if(inv[b^(v[0]<11?1<<v[0]:0)]!==x)throw Error([x,lie,step,v]);
 runs++;max=Math.max(max,step);
}
return {runs,max};
})();
if(L.runs!==32768||L.max!==15)throw Error(L);
const found=(function(masks){
const P=masks.map((m,i)=>[m,i]).filter(([m])=>m),k=11,zero=1<<k,pc=x=>{let n=0;for(;x;x&=x-1)n++;return n};
function recovery(picks,omit,e){
 const B=[];let r=0;
 const red=x=>{let t=0;for(let i=k-1;i>=0;i--)if((x>>i)&1){if(!B[i])return [x,t,i];x^=B[i][0];t^=B[i][1];}return [x,t,-1];};
 for(const at of picks){let [u,t,i]=red(masks[at]);if(i<0)throw Error("rank");B[i]=[u,t^(1<<r++)];}
 const Q=P.filter(([,i])=>i!==omit&&!picks.includes(i)).map(([x,i])=>[red(x)[1],i]);
 const mem=new Set();
 function chk(S,C,d,e,ban){
  if(pc(S)+(+C)<=1)return [S?31-Math.clz32(S):11];
  if(d<=e||pc(S)+(+C)*(d-e+1)>1<<(d-e))return null;
  const key=[S,+C,d,e,ban].join();if(mem.has(key))return null;
  for(const [u,t] of Q){const bit=1n<<BigInt(t);if(ban&bit)continue;const a=S&~u,b=S&u;
   if(pc(a)+(+C)*(d-e)>1<<(d-e-1)||pc(b)+(+C)>1<<(d-e-1))continue;
   const bn=ban|bit;
   const X=chk(a,C,d-1,e,bn);if(!X)continue;
   const Y=chk(b|(C?zero:0),false,d-1,e,bn);if(!Y)continue;
   const E=e?chk(S,C,d-1,0,bn):null;if(!e||E)return [t,X,Y,E];
  }
  mem.add(key);return null;
 }
 return chk(zero-1,true,4+e,e,0n);
}
let seed=99291;const rand=()=>seed=(Math.imul(seed,1664525)+1013904223)>>>0;
function basis(prefix,omit){
 const B=[],picks=[],G=P.slice();
 for(let i=G.length-1;i>0;i--){let j=rand()%(i+1);[G[i],G[j]]=[G[j],G[i]];}
 for(let at of prefix.concat(G.map(z=>z[1]))){if(at===omit)continue;let x=masks[at];for(let i=10;i>=0;i--)if(x>>i&1){if(B[i])x^=B[i];else{B[i]=x;picks.push(at);break;}}if(picks.length===11)return picks;}
}
for(let q=0;q<1000;q++){
 const picks=basis([],-1),main=recovery(picks,-1,1);if(!main)continue;
 let F=[];
 for(let j=0;j<11;j++){
  let got=null;
  for(let r=0;r<150&&!got;r++){
   const next=basis(picks.slice(0,j),picks[j]),tr=recovery(next,picks[j],0);
   if(tr)got=[next,tr];
  }
  if(!got)break;F.push(got);
 }
 if(F.length===11)return {picks,main,F,q};
}
return null;
})(masks);
if(!found)throw Error("missing mixed tree");
const V=(()=>{
const C=found;
const parity=x=>{let n=0;for(;x;x&=x-1)n^=1;return n;};const R=(x,j)=>parity(x&masks[j]);
function inv(B){const a=Array(2048);for(let x=0;x<2048;x++){let q=B.reduce((z,j,i)=>z|(R(x,j)<<i),0);if(a[q]!==undefined)throw Error("rank");a[q]=x;}return a;}
const inverse=[inv(C.picks),...C.F.map(z=>inv(z[0]))];
let reports=0,max=0;
for(let x=0;x<2048;x++)for(let erase=-1;erase<16;erase++)for(let lie=-1;lie<16;lie++){
 if(erase>=0&&erase===lie)continue;
 let B=C.picks,tree=C.main,y=0,step=0,branch=0,used=0n;
 const read=j=>{const bit=1n<<BigInt(j);if(used&bit)throw Error("reread");used|=bit;const t=step++;return t===erase?null:R(x,j)^+(t===lie);};
 for(let k=0;k<11;k++){let a=read(B[k]);if(a===null){branch=k+1;[B,tree]=C.F[k];k--;}else y|=a<<k;}
 const nom=inverse[branch][y];
 while(tree.length===4){const a=read(tree[0]);tree=tree[a===null?3:1+(a^R(nom,tree[0]))];if(!tree)throw Error("branch");}
 const check=inverse[branch][y^(tree[0]<11?1<<tree[0]:0)];
 if(check!==x)throw Error([x,erase,lie,step,tree,check]);
 reports++;max=Math.max(max,step);
}
return {reports,max};
})();
if(V.reports!==559104||V.max!==16)throw Error(V);
```

These are exact seam reconstruction budgets for the finite wheel family, not bounds for an underlying consecutive-prime array.