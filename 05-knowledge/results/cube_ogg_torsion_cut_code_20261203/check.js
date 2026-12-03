const ck=(x,s)=>{if(!x)throw Error(s)};
const R=[["1",1,0],["C2",2,1],["C3",3,0],["C4",4,1],["C5",5,0],["C6",6,1],["C7",7,0],["C8",8,1],["C9",9,0],["C10",10,1],["C12",12,1],["C2^2",4,2],["C2×C4",8,2],["C2×C6",12,2],["C2×C8",16,2]];
const O=[5,7,11,13,17,19,23,29,31,41,47,59,71];
const comb=(A,k,i=0)=>k?A.slice(i).flatMap((x,j)=>comb(A,k-1,i+j+1).map(q=>[x,...q])):[[]];
const test=(q,n)=>q.reduce((s,p,i)=>s+((p+1)%n===0?1<<i:0),0);
const uniq=a=>new Set(a).size;
let ok=[],banks=comb(O,4);ck(banks.length===715,"banks");
for(const q of banks){
 const s=R.map(([_,n,e])=>test(q,n));
 let h=Array(8).fill(0);for(const v of s)h[Math.min(v,15^v)]++;
 ck(Math.max(...h)>=3,"arbitrary central bit still fails");
 const g=R.map(([_,n,r])=>test(q,n)+16*(r===1));
 if(uniq(g)<15)continue;
 for(let v=1;v<32;v++)if(g.every(w=>!g.includes(w^v)))ok.push([q,v]);
}
ck(JSON.stringify(ok)==="[[[11,31,41,71],28]]","unique compression");
for(const q of [O,[17,19,23,31]])ck(uniq(R.map(([_,n])=>test(q,n)))===9,"nine profiles");
ck(uniq(R.map(([_,n,e])=>test([17,19,23,31],n)+16*(e===1)))===15,"Baby raw labels");
const codes=R.map(([_,n,r])=>test([11,31,41,71],n)^(r===1?12:0));ck(uniq(codes)===15&&!codes.includes(14),"missing cut before convention flip");
const corner=[[3,1,1],[1,3,1],[1,1,3],[3,3,3]];for(let i=0;i<3;i++)ck(corner.reduce((x,y)=>x+y[i],0)===8,"cube mean");
for(let m=0;m<15;m++)ck(corner.reduce((a,_,i)=>a+((m>>i&1)?-1:4),0)>0,"affine sign prescription");
console.log("715 Ogg banks, 31 kernels, and the cube missing cut: PASS");
