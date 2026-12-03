const ck=(x,s)=>{if(!x)throw Error(s)}, det=A=>A.length===1?A[0][0]:A[0].reduce((s,x,j)=>s+(-1)**j*x*det(A.slice(1).map(r=>r.filter((_,k)=>k!==j))),0);
const xy=[[1,0],[1,1],[2,1],[2,3],[3,1]], M=xy.map(([x,y])=>[1,x,y,x*x+y*y]), V=xy.map(([x,y])=>[x*x-y*y,2*x*y]);
const q=M.map((_,i)=>(-1)**i*det(M.filter((_,j)=>j!==i))/2);
ck(String(q)==="2,-5,5,1,-3","Radon relation");
const dot=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0);
for(const s of [1,-1])for(const t of [1,-1]){
 const e=t+1-2*s,d=6*(s-1)-e,b=6*(1-s)-3*e,c=6-b-e; // six times the physical coefficients
 const A=M.map(row=>dot(row,[c,b,d,e]));
 [6,6*s,6,6*t,2*(7-5*s+t)].forEach((x,i)=>ck(A[i]===x,"sample amplitude"));
 const edge=(i,j)=>Math.sign(det([V[i],V[j]])*A[i]*A[j]);
 ck(edge(0,1)===s&&edge(0,3)===t&&edge(1,3)===s*t,"three-port readout");
}
function P(a){return a.length?a.flatMap((v,i)=>P(a.filter((_,j)=>i!==j)).map(b=>[v,...b])):[[]]}
for(const s of [1,-1])for(const t of [1,-1]){
 const edge=(i,j)=>{const d=(j-i+4)%4;return d===1?1:d===3?-1:[s,t,-s,-t][i]};
 const a=[0,1,2,3];const H=P(a).filter(p=>p.slice(1).every((v,i)=>edge(p[i],v)===1)).length;
 ck(H===5,"square H");ck(edge(3,1)===-t&&edge(0,2)===s,"rotation");
}
console.log("Four-state square, fixed-stress parity reader and five-site forbidden cut: PASS");
