const ck=(x,s)=>{if(!x)throw Error(s)};
const rows=[[5,13,[[0,2],[0,4],[1,3]]],[6,19,[[0,3],[0,5]]],[7,57,[[0,4],[0,6],[1,3]]],[8,63,[[0,3],[0,4],[0,7]]],[8,211,[[0,5],[0,6],[0,7],[3,6],[5,7]]]];
const permutations=a=>a.length?a.flatMap((x,i)=>permutations(a.filter((_,j)=>j!==i)).map(b=>[x,...b])):[[]];
for(const [n,H,B] of rows){const A=[...Array(n).keys()],r=new Set(B.map(x=>x.join(",")));
 const arc=(i,j)=>i<j?!r.has([i,j].join(",")):r.has([j,i].join(","));
 ck(permutations(A).filter(p=>p.slice(1).every((v,i)=>arc(p[i],v))).length===H,"path count "+H);}
const phi=x=>x*x+x+1;
for(let x=1;x<1000;x++){
 ck((phi(x+2)===3*phi(x))===(x===2),"step");
 ck(phi(x)%3!==2&&phi(x)%9!==0,"norm obstruction");
}
ck((15**2-1)/2===112&&Phi(15)===211,"t15");
function Phi(t){return phi(t-1)}
console.log("Both calibrated heights at fifteen, the intervening 13 and the broken 63 step: PASS");
