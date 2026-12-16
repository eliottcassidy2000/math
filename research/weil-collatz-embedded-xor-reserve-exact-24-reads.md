# The jointly designed XOR reserve costs exactly one additional read

Fix the original fourteen products at T=1373. Require three of the newly added products to form a full four-pattern XOR triangle and require the entire fixed bank to correct two wrong answers. The exact number of additions is **ten (24 total)** in the same square. The unpinned distance-five bank takes nine, whereas insisting on the particular reserve at 2944, 1472, 1516 takes eleven additions in total.

Every one of nine additions would have to hit exactly two of the nine retained twins (omit divisor 144): each retained twin needs two further distinctions, and the full threshold sweep shows that no integer product in the square hits more than two. Sweeping all twenty named thresholds gives 69 full words at this saturation. They are sum-free under XOR, so the nine-read bank cannot include the reserve. No factor restriction is needed for the lower bound. For ten additions, the first three factor pairs below realize parity words 3139, 189673, 190634 and close the full reserve; the other seven ensure all pair distances. This does not test embedding a triangle that mixes original base queries with new queries.

```js
function inputs(){const a=[164,184,84,124,94,144,104,129,59,64],v=6144n*1373n+1n,R=2124n*v-895n,N=v*R;
const mod=(x,p)=>(x%p+p)%p;
const m=a.map(c=>(BigInt(c)*N-mod(BigInt(c)*1229n-4n*1227n,6144n))/4n);m.push(...m.map(x=>x+12n));
const W=(y,c=0)=>m.reduce((w,d,h)=>w|Number((BigInt(y)*N/4n+BigInt(c))/d&1n)<<h,0);
const data=[[3612,0],[4032,0],[5704,0],[6016,-376],[6136,0],[6192,-387],[7176,0],[7224,0],[7316,0],[7316,-165],[7488,0],[7544,0],[7708,0],[7708,25]];
const res=[2944,1472,1516];const bit=(u,i,j)=>((u>>i)^(u>>j))&1;
const S=[];for(let y=4;BigInt(y/4)*v<=R;y+=4)if(!data.some(([z,c])=>y===z&&c===0)&&!res.includes(y))S.push([y,W(y)]);
return {a,v,R,N,m,W,data,res,bit,S};}
const {R,N,m,data}=inputs();
const base=data.map(([y,c])=>BigInt(y)*N/4n+BigInt(c));
const word=p=>m.reduce((s,d,i)=>s|(Number(p/d&1n)<<i),0);
const t=w=>((w^(w>>10))&1023)&~(1<<5);
const pc=x=>{let n=0;while(x){x&=x-1;n++;}return n;};
for(let i=0;i<10;i++)if(base.filter(p=>((word(p)>>i)^(word(p)>>(i+10)))&1).length!==3)throw Error('baseline');
const E=[];for(let i=0;i<20;i++)for(let k=1n;k*m[i]<=R*R;k++)E.push([k*m[i],1<<i]);
E.push([R*R+1n,0]);E.sort(([x],[y])=>x<y?-1:x>y?1:0);
const eligible=new Set();let w=0;
for(let i=0;i<E.length;){const at=E[i][0];while(E[i]?.[0]===at)w^=E[i++][1];
 if(i===E.length)break;let c=pc(t(w));
 if(c>2)throw Error('retained-twin cap');if(c===2)eligible.add(w);
}
if(eligible.size!==69)throw Error('saturated words');
for(let x of eligible)for(let y of eligible)if(x<y&&eligible.has(x^y))throw Error('XOR triple');
const C=[["121824075421563612636","6858577866","17762293846"],["184701017574628702535","11572287599","15960631465"],["63934967621986858567","6612570641","9668700887"],["287593994427270674130","16533308046","17394824655"],["287593994427270674154","16388824826","17548176729"],["152355667524734641716","9791031852","15560736583"],["152355667524734641719","9067054791","16803214609"],["215534902668920237211","13758627063","15665436797"],["192107195857081080984","11309159497","16986867672"],["285062290626636442777","16516891523","17258834099"]];
const fresh=C.map(([p,d,e])=>{p=BigInt(p);d=BigInt(d);e=BigInt(e);if(d<1n||e<d||e>R||d*e!==p)throw Error('factor');return p;});
const B=[...base,...fresh],U=B.map(word),[x,y,z]=fresh.slice(0,3).map(word);
if((x^y)!==z||new Set(m.map((_,k)=>2*(x>>k&1)+(y>>k&1))).size!==4||B.length!==24||new Set(B).size!==24)throw Error('XOR or freshness');
for(let i=0;i<20;i++)for(let j=0;j<i;j++)if(U.reduce((s,w)=>s+(((w>>i)^(w>>j))&1),0)<5)throw Error('distance');

```
