'use strict';
const ok=(x,m)=>{if(!x)throw Error(m);};
const eq=(a,b,m)=>ok(JSON.stringify(a)===JSON.stringify(b),m+': '+JSON.stringify(a));
const range=n=>Array.from({length:n},(_,i)=>i);
const comb=(A,k)=>k===0?[[]]:A.flatMap((v,i)=>comb(A.slice(i+1),k-1).map(r=>[v,...r]));
function tournament(n,rev){let a=range(n).map(()=>Array(n).fill(false)), R=new Set(rev.map(e=>e.join()));
for(const [i,j] of comb(range(n),2)){a[i][j]=!R.has([i,j].join());a[j][i]=!a[i][j];}return a;}
function quart(a,U){return U.map(u=>U.filter(v=>a[u][v]).length).sort().join('');}
function words(a){let W=[];function f(p){if(p.length===a.length){W.push(p);return;}
for(const v of range(a.length))if(!p.includes(v)&&(!p.length||a[p.at(-1)][v]))f([...p,v]);}f([]);return W;}
function cyc(a,k){let n=0;function f(p){if(p.length===k){if(a[p.at(-1)][p[0]])n++;return;}
for(let v=p[0]+1;v<a.length;v++)if(!p.includes(v)&&a[p.at(-1)][v])f([...p,v]);}for(const i of range(a.length))f([i]);return n;}
const S=['0123','1113','0222','1122'];
const R=[[0,2],[0,3],[1,3]],code=bits=>tournament(4,R.filter((_,i)=>+bits[i]));
const lines=[['000','111','blue',0,3],['010','101','blue',3,3],['001','110','black',1,3],['100','011','black',2,3]];
for(const [u,v,color,t,w] of lines){eq([...u].map(x=>1-+x).join(''),v,'complement');
eq(u[0]===u[2]?'blue':'black',color,'fixed by reflected converse');eq([u,v].map(x=>S.indexOf(quart(code(x),range(4)))),[t,w],'literal line endpoints');}
eq(words(code('010')).map(x=>x.map(v=>v+1).join('')),['1234','2341','2413','3412','4123'],'five marked frames');
eq(cyc(code('010'),4),1,'unique directed quadrilateral');
const dot=([a,b,c],[d,e,f])=>a*d+2*b*e+c*f;
eq([dot([1,1,1],[1,-1,1]),dot([1,1,-1],[-1,1,1])],[0,0],'weighted blue and black right angles');
for(const [m,H,C5] of [[107,13,2],[220,15,3]]){
let a=tournament(5,comb(range(5),2).filter((_,i)=>m>>i&1));eq(comb(range(5),4).map(U=>S.indexOf(quart(a,U))),[3,2,3,1,3],'indexed 4-card deck');
eq([words(a).length,cyc(a,3),cyc(a,5)],[H,4,C5],'5-card response');}
const P=range(5).map(u=>range(5).map(v=>[1,2].includes((v-u+5)%5)));
for(let k=2;k<=4;k++)for(let U of comb(range(5),k))
 ok(range(5).some(v=>!U.includes(v)&&new Set(U.map(u=>P[v][u])).size===2),'five-cycle prime check');
for(let u of [0,1])for(let g of [0,1]){
 let a=tournament(4,[[0,2],[1,3],[0,3],[1,2]].filter((_,i)=>[!u,u,!g,g][i]));
 eq(quart(a,range(4)),g?'0123':'1122','involutive 4-card type');
}
const omega=y=>[0,2,3,1][y];
function expand(L,n){let M=range(n).map(i=>range(4).map(x=>4*i+x));for(let [a,b,c,d] of L)
 for(let x of range(4))for(let y of range(4))M.push([4*a+x,4*b+y,4*c+(x^y),4*d+(x^omega(y))]);return M;}
function cover(L,n){let m=new Map();for(let U of L)for(let [i,j] of comb([...U].sort((a,b)=>a-b),2)){ok(i!==j&&!m.has([i,j].join()),'each pair used at most once');m.set([i,j].join(),1);}
 eq(m.size,n*(n-1)/2,'pair cover');}
let L=[[0,1,2,3]];for(let n of [4,16,64]){cover(L,n);L=expand(L,n);}
const C=code('010'), W=words(C), labels=W.map(w=>R.map(([i,j])=>+!C[w[i]][w[j]]).join(''));
eq(labels,['010','011','101','111','110'],'central colours');
const reloc=(i,j)=>range(4).some(v=>W[i].filter(w=>w!==v).join()===W[j].filter(w=>w!==v).join());
for(const [i,j] of comb(range(5),2))
 eq(reloc(i,j),[1,4].includes(i)!==[1,4].includes(j),'central relocation K2,3');
function P5(a){if(a.length===5)return reloc(a.at(-1),a[0])?1:0;
 return range(5).filter(v=>!a.includes(v)&&reloc(a.at(-1),v)).reduce((s,v)=>s+P5([...a,v]),0);}
eq(P5([0,2]),2,'exactly two pentagons after adding the internal blue edge');
console.log('PASS: four literal lines; five frames; prime obstruction; same labelled quartet deck, different H; exact F4 refinement.');
