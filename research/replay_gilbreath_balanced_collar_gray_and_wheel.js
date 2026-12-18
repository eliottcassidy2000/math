"use strict";
function e(g){let a=g.slice(),r=[];while(a.length){r.push(a[0]);a=a.slice(1).map((x,i)=>Math.abs(x-a[i]));}return r;}
function test(b){if(!b)throw Error("certificate");}
for(let r=1;r<=12;r++){
 const L=Array.from({length:r},(_,j)=>2**(j+1)), S=2**(r+1);
 let prior=null;const signs=new Set(),z=[];
 for(let x=1;x<S;x+=2){
  const t=[...L,x,S-x,...L.slice().reverse()], E=e(t),F=e(t.slice().reverse());
  test(E[r]===1&&F[r]===1&&E.at(-1)===0&&F.at(-1)===0);
  test(t.reduce((a,b)=>a+b,0)===6*2**r-4);
  let v=x,w=S-x, word="",mirror="";
  for(const a of L.slice().reverse()){test(v!==a&&w!==a);word+=+(v>a);mirror+=+(w>a);v=Math.abs(v-a);w=Math.abs(w-a);}
  const b=Array.from(((x-1)/2).toString(2).padStart(r,"0"),Number);
  test(word===b.map((n,j)=>j===0?n:1^b[j-1]^n).join(""));
  test(word[0]!==mirror[0]&&word.slice(1)===mirror.slice(1));
  if(prior!==null)test(Array.from(word).filter((v,j)=>v!==prior[j]).length===1);
  prior=word;signs.add(word);z.push(E.indexOf(0));
 }
 test(signs.size===2**r);
 if(r===2)test(z.join()==="5,3,3,5");if(r===3)test(z.every(x=>x===7));
}

function isPrime(p){if(p<2)return false;for(let d=2;d*d<=p;d++)if(p%d===0)return false;return true;}
for(let r=1;r<=14;r++){
 const N=2**r, left=Array.from({length:r+1},(_,j)=>2**(j+1)-2);
 const offsets=[...left,...left.map(x=>6*N-4-x),...Array.from({length:N},(_,j)=>2*N-1+2*j)];
 const over=[];
 for(let p=N+1;p<=N+2*r+2;p++)if(isPrime(p)&&new Set(offsets.map(x=>x%p)).size===p)over.push(p);
 test(over.join()===(r===2?"5":r===3?"11":""));
}
