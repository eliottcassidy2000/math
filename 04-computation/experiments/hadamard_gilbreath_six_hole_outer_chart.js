const A=[0,16,18,28,30,34,36,40], P=18540463;
const fold=a=>a.slice(1).map((v,i)=>Math.abs(v-a[i]));
function apex(a){let g=a.slice(1).map((v,i)=>(v-a[i])/2);while(g.length>1)g=fold(g);return g[0];}
function edge(g){let s=0;while(g.length){s+=g.at(-1);g=fold(g);}return s;}
function extend(a){let g=a.slice(1).map((v,i)=>(v-a[i])/2);
let intervals=[edge(g.slice(0,-1).reverse()),edge(g.slice(1))],out=[];
for(let j=0;j<2;j++){for(let y=1;y<=intervals[j];y++){
const x=j?a.at(-1)+2*y:a[0]-2*y;
const b=j?[...a,x]:[x,...a];
if(apex(j?b.slice(1):b.slice(0,-1))===0)out.push([b,x,j]);}}
return out;}
function sieve(a){return [3,5,7,11,13,17,19,23,29,31,37].every(p=>new Set(a.map(v=>(v%p+p)%p)).size<p);}
function prime(n){if(n<2)return false;for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true;}
function neighbors(){let l,r;for(l=A[0]-1;!prime(P+l);l--);for(r=A.at(-1)+1;!prime(P+r);r++);
return [l,r,apex([l,...A.slice(0,-1)]),apex([...A.slice(1),r]),apex([l,...A]),apex([...A,r])];}
function check(){
const points=[0,1,2,3,4,5]; const match = a => a.length===0?[[]]:a.slice(1).flatMap(j=>match(a.filter(x=>x!==a[0]&&x!==j)).map(b=>[[a[0],j],...b]));
const key=a=>a.map(e=>e.slice().sort().join("")).sort().join("/");
const M=match(points);const P=[];
function scan(ids,seen,start){if(ids.length===5){P.push(ids);return;}
for(let i=start;i<M.length;i++){let es=M[i].map(e=>e.join(""));if(es.every(e=>!seen.has(e)))scan([...ids,i],new Set([...seen,...es]),i+1);}}
scan([],new Set(),0);
function image(p){const mm=M.map(a=>M.findIndex(b=>key(a.map(e=>e.map(j=>p[j])))===key(b)));
return P.map(a=>P.findIndex(b=>a.map(i=>mm[i]).sort((x,y)=>x-y).join()===b.join()));}
const p=[0,1,5,3,4,2],q=[0,1,2,4,3,5]; // 7 swaps holes 10 and 24; 5 swaps 12 and 22
const f=image(p),g=image(q);
function orbits(F,G){const out=[];const left=new Set(points);while(left.size){const s=new Set([left.values().next().value]);for(const v of s){s.add(F[v]);s.add(G[v]);}out.push(s.size);for(const v of s)left.delete(v);}return out.sort((a,b)=>a-b);}
if(P.length!==6||M.length!==15||orbits(p,q).join()!=="1,1,2,2"||orbits(f,g).join()!=="2,4")throw Error("charts");
const a=A,b=[...a,58];function pay(z){
let left=z[0]-1,right=z.at(-1)+1;while(!prime(18540463+left))left--;while(!prime(18540463+right))right++;
return [left,right,apex([left,...z.slice(0,-1)]),apex([...z.slice(1),right])];}
function wheel(z){const ps=[],hs=[];for(let i=0;i<=z.at(-1);i++){const n=18540463+i;if(prime(n))ps.push(i);else if(n%2&&n%3)hs.push(i);}if(ps.join()!==z.join())throw Error("prime block");return hs;}
if(pay(a).join()!=="-26,58,2,0"||pay(b).join()!=="-26,76,1,2"||apex(a)!==3||apex(b)!==3||wheel(a).length!==6||wheel(b).length!==11)throw Error("wheel");
return {synthemes:M.length,pentads:P.length,ordinary:orbits(p,q),outer:orbits(f,g),sixHoles:wheel(a),elevenHoles:wheel(b),first:pay(a),second:pay(b)};}
console.log(check());
