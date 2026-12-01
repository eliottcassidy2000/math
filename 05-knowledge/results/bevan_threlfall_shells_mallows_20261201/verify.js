const assert=(x)=>{if(!x)throw Error("assertion failed")};
function prod(a,b){const r=Array(a.length+b.length-1).fill(0n);for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)r[i+j]+=a[i]*b[j];return r}
const one=j=>Array(j).fill(1n);
function shell(n,k=0){let a=[1n];for(let j=k+1;j<=n;j++)a=prod(a,one(j));return a}

function* perms(a){if(!a.length){yield [];return} for(let i=0;i<a.length;i++)for(const p of perms(a.filter((_,j)=>j!==i)))yield [a[i],...p]}
const inv=a=>a.reduce((s,x,i)=>s+a.slice(i+1).filter(y=>y<x).length,0);
const st=a=>a.map(x=>1+a.filter(y=>y<x).length).join('');
const hist={};const totals=Array(22).fill(0);
for(const p of perms([1,2,3,4,5,6,7])){
 const m=inv(p);totals[m]++;
 const W=[0,1,2].map(i=>st(p.slice(i,i+5)));
 for(const x of new Set(W)){const a=hist[x]??=Array.from({length:22},()=>[0,0,0]); const t=W.filter(y=>y===x).length;a[m][0]+=t;a[m][1]++;if(t>1)a[m][2]++;}
}

assert(JSON.stringify(totals.slice(7,10))==='[359,455,531]');
assert(JSON.stringify(hist['51234'].slice(7,10))==='[[12,12,0],[15,15,0],[18,18,0]]');
assert(hist['15243'][9][0]===18 && hist['15243'][9][1]===17 && hist['15243'][9][2]===1);
assert(inv([1,7,2,6,3,5,4])===9 && [0,2].every(i=>st([1,7,2,6,3,5,4].slice(i,i+5))==='15243'));
assert(12n*455n>15n*359n && 15n*531n<18n*455n);
const expected=new Map([[7,[[5,4,8],[5,6,13]]],[8,[[6,6,11],[6,9,17]]],[10,[[8,11,18],[8,17,27]]],[11,[[9,15,22],[9,21,33]]],[13,[[11,23,31],[11,32,47]]],[14,[[12,27,38],[12,39,53]]],[15,[[13,32,44],[13,46,61]]],[16,[[14,38,50],[14,53,70]]],[17,[[15,44,57],[15,61,79]]],[18,[[16,50,65],[16,70,88]]],[19,[[17,57,73],[17,79,98]]],[21,[[19,72,90],[19,99,120]]],[23,[[21,89,108],[21,121,145]]],[24,[[22,98,118],[22,133,158]]],[29,[[27,150,176],[27,201,230]]]]);
for(let n=3;n<=36;n++){
 const F=shell(n),bad=[];
 for(let k=2;k<=n-2;k++){
  const B=shell(n,k);
  for(let h=0;h<=k*(k-1)/2;h++){
   let fell=false;
   for(let m=h;m<B.length+h-1;m++){
     const d=B[m+1-h]*F[m]-B[m-h]*F[m+1];
     if(d<0n)fell=true;
     if(d>0n&&fell){bad.push([k,h,m]);break;}
   }
  }
 }
 assert(JSON.stringify(bad)===JSON.stringify(expected.get(n)||[]));
}
const residue=(a,m)=>a.reduce((R,x,i)=>{R[i%m]+=x;return R},Array(m).fill(0n));
assert(residue(shell(7,5),4).join()==='10,11,11,10');
assert(residue(shell(7),4).join()==='1260,1260,1260,1260');
console.log("S7 enumeration, overlap witness, and all (n,k,h) through n=36 verified.");