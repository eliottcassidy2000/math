# Frankl 161: no both-constant P3+K2 lift with two empty inactive banks

**Restricted exclusion.** In the stabilized seven-edge split two-witness branch with \(P_3+K_2\) as active exterior graph, suppose both other tight marks are constant on all \(x\)-edge bases. If each of their basis families has exactly one inactive trace, the chart has no lift at any remaining original ground size \(15\le n\le18\). Inactive-trace splits and the one-varying case are not addressed. This does not move the general bound.

Use the notation, shell, and no-triple assumptions of [the tagged lift budget](https://github.com/eliottcassidy2000/math/commit/3e370db856af93c507cc5a577e65201085f3f155). Each single inactive trace must be empty since the intersection of the bases of a tight mark is just that mark. Thus all \(y\)- and \(z\)-bases live on the active points and the witnesses, with their respective tight mark adjoined. None uses both witnesses, and any using one witness has an independent active mask, as in [the triangle-plus-edge both-constant exclusion](https://github.com/eliottcassidy2000/math/commit/081b74bf075189ea716f0208cbcc7078514e8d46).

## 1. Cross-layer compatibility restricts the absorber

A pairwise union \(B_y\cup B_z\) is a physical \(x\)-free row. If it carries a witness and an active edge, it contains a packet facet in \(H\); upward closure puts the whole union in \(H\cap L=P_x\). With both witnesses it would have to equal the top \(M\), impossible because it has empty inactive trace. With just one witness it has to be the corresponding secondary absorber \(E_u\) or \(E_v\). Consequently all qualifying unions of the same tag coincide. Qualifying unions cannot occur for both tags: that would make both absorbers inactive-empty, but \(E_u\cup E_v=M\).

The baseline in \(H\) is \(n+4+3l=n+25\), since the seven nonempty edge unions give 21 packet rows in the \(00\) trace. In \(10,01,11\) the packet outputs omit all inactive points, so none is a shell row. Each singleton trace has at least 13 outputs by the tagged independent-mask bound. The double trace has at least five: the independently chosen basis-pair unions have empty intersection on the active ground, to which the untagged join bound applies, and each active output has at least one witness tag. Hence with room for at most 40 rows across these three traces, each singleton family needs at most 22 projected rows, and their combined budget before the double trace is at most 35.

## 2. Replay and the missing fourth edge

Encode the path edges by masks 3 and 5 (center bit 1), the disjoint edge by 24, and the witness tags by bits 32 and 64. Enumerate representative subfamilies, using an antichain with empty intersection and the rank-four minimum. Selecting a basis that omits the first outstanding coordinate is enough to extract a subfamily from any actual family, and omitting excess bases cannot increase any packet count. There are 1,936 listed subfamilies and 19,379 candidate pairs within the combined singleton budget. The physical cross-layer rule leaves only two pairs costing at most 40, exchanged by swapping the witnesses. In both, the two subfamilies coincide, namely
\[
         \{38,29,27\}\quad\text{or}\quad\{70,29,27\},
\]
and each of the three trace costs is 13. At \(n\ge17\), \(n+25+39>80\), an immediate contradiction.

For \(n=15,16\), at least one basis family equals the extracted subfamily **exactly**. The replay checks that any additional permissible incomparable basis yields an extra row in its own singleton layer. Adding a basis to each family would require at least 41 rows, beyond either budget.

The pairwise union of the tagged mask (38 or 70) with 29 has full active support, the corresponding single witness, and no inactive point. It contains an active edge, so the corresponding absorber has empty inactive trace. Every witness-free complete edge base is a subset of this absorber, by the split absorber containment, and therefore also has empty inactive trace. It carries both \(y,z\) but neither witness. It must contain a basis from the unchanged family, and its witness-free options are just 29 and 27. Thus the base can have only three active masks: 29, 27, or their union 31. The four required witness-free complete edge bases cannot be distinct. This rules out the last budget cases.

## Exact replay

```js
function run(){
 const E=[3,5,24],L=[3,5,7,24,27,29,31],T=31,U=127,W=96, p=(x)=>{let n=0;for(;x;x&=x-1)n++;return n};
 const pop=x=>{let n=0;for(;x;x&=x-1n)n++;return n};const bit=x=>1n<<BigInt(x);
 const pt=b=>L.reduce((v,s)=>v|bit(s|b|32)|bit(s|b|64)|bit(s|b|96),0n);
 const opts=Array.from({length:128},(_,x)=>x).filter(x=>p(x)>=3&&(x&W)!==W&&(!(x&W)||!E.some(e=>(x&e)===e)));
 const under=(x,y)=>(x&y)===x, G=new Map;
 function rec(om,v,as){
  if(pop(v)>22)return;
  const id=as.reduce((s,x)=>s|bit(x),0n);if(G.has(id))return;
  if(om===U){G.set(id,{as,v,c:pop(v)});return;}
  const b=(U^om)&-(U^om);
  for(const x of opts)if(!(x&b)&&!as.some(y=>under(x,y)||under(y,x)))rec(om|(U^x),v|pt(x),[...as,x]);
 }
 rec(0,0n,[]);
 const all=[...G.values()], valid={}, pre={};let best=80,min=null,audits=0,bad=0, tight=[];
 for(let i=0;i<all.length;i++)for(let j=i;j<all.length;j++){
  const A=all[i],B=all[j],base=A.c+B.c;if(base>35)continue;
  let a=0,b=0,d=0n,ok=true;audits++;
  outer:for(const x of A.as)for(const y of B.as){
   const u=x|y;d|=pt(u);
   if(!(u&W)||!E.some(e=>(u&e)===e))continue;
   if((u&W)===W){ok=false;break outer;}
   if((u&W)===32){if(a&&a!==u){ok=false;break outer;}a=u;}else{if(b&&b!==u){ok=false;break outer;}b=u;}
   if(a&&b){ok=false;break outer;}
  }
  const val=base+pop(d);pre[val]=(pre[val]||0)+1;
  if(!ok){bad++;continue;}valid[val]=(valid[val]||0)+1;
  if(val<=40)tight.push({A:A.as,B:B.as,val});if(val<best){best=val;min={A:A.as,B:B.as,base,d:pop(d),a,b};}
 }
 return {charts:all.length,audits,bad,best,min,tight};
}
const r=run(), A=[38,29,27],B=[70,29,27],L=[3,5,7,24,27,29,31],E=[3,5,24];
if(r.charts!==1936||r.audits!==19379||r.best!==39||
 JSON.stringify(r.tight)!==JSON.stringify([{A,B:A,val:39},{A:B,B,val:39}]))throw Error(JSON.stringify(r));
const rank=x=>x.toString(2).replace(/0/g,"").length;
for(const S of [A,B]){
 const output=new Set(S.flatMap(b=>L.flatMap(s=>[s|b|32,s|b|64,s|b|96])));
 for(let b=0;b<128;b++){
  if(rank(b)<3||(b&96)===96||((b&96)&&E.some(e=>(b&e)===e)))continue;
  if(S.some(x=>(x&b)===x||(x&b)===b))continue;
  if(L.every(s=>[s|b|32,s|b|64,s|b|96].every(x=>output.has(x))))throw Error("zero-cost extension");
 }
}
console.log(r);
```
