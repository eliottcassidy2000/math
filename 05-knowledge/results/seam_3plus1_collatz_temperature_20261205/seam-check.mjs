
const slots=['03','06','57','05','13','23','14','17','46','24','25'];
const bars=['03','12','45','67'];
const polys=[
 {moves:['06','+67','75','50','+03','30'],k:[2,1,2,1],neg:[false,true,false,false]},
 {moves:['32','-12','13'],k:[1,2,1,2],neg:[false,false,true,false]},
 {moves:['17','-67','64','41'],k:[1,1,1],neg:[false,true,false]},
 {moves:['25','-45','42'],k:[0,0],neg:[false,true]}
];
function assert(x,m){if(!x)throw Error(m);}
const perm=[[0,1,2,3]];
function det(A){
 if(A.length===1)return A[0][0];
 return A[0].reduce((s,v,i)=>s+(-1)**i*v*det(A.slice(1).map(a=>a.filter((_,j)=>i!==j))),0);
}
const B=[];
for(const p of polys){
 let bal=Array(8).fill(0),coord=Array(4).fill(0);
 for(const x of p.moves){
   const signed=x[0]==='-'||x[0]==='+',w=signed?x.slice(1):x;
   const [a,b]=[+w[0],+w[1]];
   const s=x[0]==='-'?-1:1;
   bal[a]-=s;bal[b]+=s;
   if(signed){const j=bars.indexOf(w);assert(j>=0,"bar label");coord[j]+=s;}
   else assert(slots.includes(w[0]<w[1]?w:w[1]+w[0]),"slot label");
 }
 assert(bal.every(x=>x===0),"circuits");
 B.push(coord);
}
assert(det(B)===1||det(B)===-1,"bar lattice basis");
const signed=[];
for(let m=0;m<16;m++)if(B.every(r=>r.reduce((s,x,j)=>s+x*(m>>j&1),0)&1))signed.push(m);
assert(signed.join()==="14","unique bar sign");
const eu=[3,1,1,1,2,1,1,2];
const hs=[{3:2,6:0,5:1},{8:0,4:1,7:0},{9:1,4:0,5:0},{0:0,8:1,9:0},
 {1:1,2:1,6:0},{0:2,2:-1,7:0},{0:0,4:0,10:1},{1:1,5:1,11:0}];
const matches=[[0,3,0,6,2],[3,8,3,9,1],[0,5,3,0,1],[1,4,1,7,1],[2,4,2,5,0],[1,8,2,9,1],
[4,1,4,6,1],[5,0,5,7,2],[4,2,5,2,0],[6,0,7,5,1],[6,4,7,1,1],[6,10,7,11,1]];
assert(hs.every((r,j)=>Object.values(r).reduce((s,v)=>s+v,0)===eu[j]),"Euler");
assert(matches.every(([i,r,j,s,k])=>hs[i][r]+hs[j][s]===k),"twists");
const mul=(a,b)=>[[a[0][0]*b[0][0]+a[0][1]*b[1][0],a[0][0]*b[0][1]+a[0][1]*b[1][1]], [a[1][0]*b[0][0]+a[1][1]*b[1][0],a[1][0]*b[0][1]+a[1][1]*b[1][1]]];
for(const p of polys){
 let G=[[1,0],[0,1]];const v=[[1,0]];
 for(const k of p.k){G=mul([[k,1],[-1,0]],G);v.push([G[0][0],G[1][0]]);}
 assert(G.join()==="-1,0,0,-1"&&p.neg.filter(x=>x).length===1,"linear return");
 assert(v.every(([x,y])=>y<=0),"all steps lower half-plane");
}
console.log({barProjection:B,barSigns:signed,eulerTwistSolution:hs,
 projectivePorts:20,nonzero19Vectors:19*19-1,
 slotCycleRank:slots.length-8+1,expandedCycleRank:slots.length+bars.length-8+1});
