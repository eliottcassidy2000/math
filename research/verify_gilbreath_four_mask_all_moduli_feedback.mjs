function solve(p,n,depth){
const N=1<<n,full=(1<<N)-1;const pc=x=>{let c=0;for(;x;x&=x-1)c++;return c}, rows=[],seen=new Set();
for(let s=0;s<4*n;s++)for(let g=0;g<N;g++){
const rr=Array(p).fill(0), f=Array.from({length:n},(_,j)=>(g>>j&1)?Math.max(1,s+1-4*j)%p:1);
for(let x=0;x<N;x++){let a=1;for(let j=0;j<n;j++)if(x>>j&1)a=a*f[j]%p; rr[a]|=1<<x;}
const key=rr.slice().sort((a,b)=>a-b).join(',');if(!seen.has(key)){seen.add(key);rows.push({s,g,f,rr});}}
let memo=new Map();
function win(c,e,d){
if(pc(c|e)<=1)return 1;
if(!d || pc(c)*(1+d*(p-1))+pc(e)>p**d)return 0;
let k=[c,e,d].join(',');if(memo.has(k))return memo.get(k);
for(let i=0;i<rows.length;i++){let plans=[];for(let a=0;a<p;a++){let t=rows[i].rr[a], h=win(c&t,(e&t)|(c&~t),d-1);if(!h)break;plans.push(h);}
if(plans.length===p){let v=[i,...plans];memo.set(k,v);return v;}}
memo.set(k,0);return 0;
}
const tree=win(full,0,depth);return {p,rows,tree,states:memo.size};}
function fixed(p){const {rows}=solve(p,4,0);let masks=[];for(let x=0;x<16;x++)for(let y=0;y<x;y++)masks.push([x,y]);const sig=rows.map(({rr})=>masks.map(([x,y])=>+!rr.some(t=>(t>>x&1)&&(t>>y&1))));for(let k=3;k<=4;k++){
let tally=Array(120).fill(0);function dfs(i,j,chosen){if(!j)return chosen;for(let h=i;h<rows.length;h++){const a=sig[h];if(tally.some((v,l)=>v+a[l]+j-1<3))continue;for(let l=0;l<120;l++)tally[l]+=a[l];const w=dfs(h,j-1,[...chosen,h]);if(w)return w;for(let l=0;l<120;l++)tally[l]-=a[l];}}
const w=dfs(0,k,[]);if(w)return w.map(i=>rows[i].f);}
}

function products(f){let a=[1];for(const z of f)a=a.concat(a.map(x=>x*z));return a;}
function bad(f){let a=products(f), b=new Set; if(new Set(a).size!==16)throw Error("integer collision"); for(let i=0;i<16;i++)for(let j=0;j<i;j++){let d=Math.abs(a[i]-a[j]);for(let t=1;t*t<=d;t++)if(d%t===0){b.add(t);b.add(d/t);}} return b;}
let sets=[[14,10,6,2],[15,11,7,3],[16,12,8,4]].map(bad);
let C=[...sets[0]].filter(q=>q>1&&sets.every(S=>S.has(q))).sort((a,b)=>a-b);
if(C.length!==71 || C.at(-1)!==672)throw Error("finite reduction "+C.length);
const cheap=[9,8,6,5,7,5,5,5,5,4,5,4,4,4,4];
const fourGap=[];
function replay({p,rows,tree}, depth){
function dfs(node,x,spent,left,path){
if(node===1){const s=path.reduce((a,y)=>[a[0]&y[0], (a[1]&y[0])|(a[0]&~y[0])],[65535,0]);if((s[0]|s[1])!==1<<x)throw Error("decode");return;}
if(!left||!node)throw Error("bad depth");
const r=rows[node[0]], y=products(r.f)[x]%p;
for(let z=0;z<p;z++)if(!spent||z===y)dfs(node[z+1],x,spent||z!==y,left-1,[...path,[r.rr[z]]]);
} for(let x=0;x<16;x++)dfs(tree,x,false,depth,[]);
}
for(const q of C){
const a=q<=16?cheap[q-2]:q===18?5:4;
if(solve(q,4,a-1).tree)throw Error("adaptive lower "+q);
const w=solve(q,4,a);if(!w.tree)throw Error("adaptive upper "+q);
replay(w,a);
if(a===4 && !fixed(q))fourGap.push(q);
}
if(String(fourGap)!=='14,20,21,42') throw Error('gap '+fourGap);

console.log('Checked 71 exceptional moduli; four-read feedback gaps: '+fourGap);
