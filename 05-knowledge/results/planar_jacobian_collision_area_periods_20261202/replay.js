"use strict";
const assert=(b,m)=>{if(!b)throw Error(m);};
const add=(P,Q)=>Array.from({length:Math.max(P.length,Q.length)},(_,i)=>(P[i]??0n)+(Q[i]??0n));
const scale=(P,c)=>P.map(x=>c*x);
const product=(P,Q)=>P.reduce((S,c,i)=>add(S,[...Array(i).fill(0n),...scale(Q,c)]),[]);
const deriv=P=>P.slice(1).map((c,i)=>c*BigInt(i+1));
const degree=P=>P.findLastIndex(x=>x!==0n);
const mon=j=>[...Array(j).fill(0n),1n];
// Compute m times the rational-differential operator without fractions.
function model(m,roots,mults){
 const factors=roots.map(a=>[-BigInt(a),1n]),mulAll=P=>P.reduce(product,[1n]);
 const R=mulAll(factors);
 const C=mults.reduce((z,v,i)=>add(z,scale(mulAll(factors.filter((_,j)=>j!==i)),BigInt(v))),[]);
 return j=>add(scale(product(R,deriv(mon(j))),BigInt(m)),
                 product(add(scale(deriv(R),BigInt(m)),C),mon(j)));
}
let kChecks=0;
for(let m=2;m<=9;m++)for(let r=1;r<=6;r++){
 const L=model(m,Array.from({length:r},(_,i)=>i-2),Array.from({length:r},(_,i)=>1+(i%(m-1))));
 for(let j=0;j<16;j++){assert(degree(L(j))===r-1+j,"Kummer degree staircase");kChecks++;}
}
const ell=model(2,[-1,0,1],[1,1,1]);
assert(ell(0).join()==="-3,0,9","elliptic exact weighted control: mL(1)=3f'");
// Sparse exact bivariate check; coordinates are [r,y].
const parse=s=>s.split(",").map(Number);
const poly=(...a)=>new Map(a.filter(([i,j,c])=>c).map(([i,j,c])=>[i+","+j,BigInt(c)]));
function push(F,i,j,c){const k=i+","+j;F.set(k,(F.get(k)??0n)+c);}
function dp(F,h){
 const out=new Map();
 for(const [k,c] of F){const e=parse(k),v=e[h];if(v){e[h]--;push(out,...e,c*BigInt(v));}}
 return out;
}
function mul(F,G){
 const out=new Map();
 for(const [a,c] of F)for(const [b,d] of G){const [i,j]=parse(a),[k,l]=parse(b);push(out,i+k,j+l,c*d);}
 return out;
}
const minus=(F,G)=>{const out=new Map(F);for(const[k,c]of G)push(out,...parse(k),-c);return out;};
const norm=F=>[...F].filter(([,c])=>c!==0n).map(([k,c])=>k+":"+c).sort().join(";");
const at=(F,s)=>{
 let out=new Map();for(const [k,c]of F){const[i,j]=parse(k);push(out,i+j,0,c*s**BigInt(j));}return out;
};
const P=poly([0,2,3],[0,0,2],[2,0,-2]),Q=poly([0,3,1],[2,1,-1]);
const J=minus(mul(dp(P,0),dp(Q,1)),mul(dp(P,1),dp(Q,0)));
assert(norm(J)==="3,0:4","pulled-back determinant");
assert(norm(at(P,1n))==="0,0:2;2,0:1"&&norm(at(Q,1n))==="","positive collision");
assert(norm(minus(at(P,1n),at(P,-1n)))===""&&norm(minus(at(Q,1n),at(Q,-1n)))==="","reflection");
assert(norm(minus(mul(poly([1,0,2]),mul(poly([1,0,2]),mul(poly([1,0,2]),poly([1,0,2])))),poly([4,0,16])))==="","one-root displacement");
console.log({kChecks,analyticCollision:true,polynomialMapInOriginalX:false});
