const degree=x=>x===0n?-1:x.toString(2).length-1;
const div=(f,g)=>{let q=0n,k=degree(g);while(degree(f)>=k){const s=BigInt(degree(f)-k);q^=1n<<s;f^=g<<s;}if(f)throw Error('not exact');return q;};
const test=P=>{
 const S=P.reduce((a,b)=>a+b,0),t=P.length,W=[0];
 let subsets=[0];for(const p of P){W.push(...subsets);subsets=subsets.concat(subsets.map(s=>s+p));}
 const flag=c=>W.reduce((x,w)=>x^(Math.max(0,c-w)%2),0);
 let Q=1n;for(let w=0;w<=S;w++)if(flag(w+1)^flag(w-1))Q^=1n<<BigInt(w);
 let got=[];while(Q!==1n){const d=degree(Q),e=degree(Q^(1n<<BigInt(d)));const p=e<0?d:d-e;
  if(p<=0)throw Error([P,got]); got.push(p); Q=div(Q^1n,1n^(1n<<BigInt(p))); }
 got.push(S-got.reduce((a,b)=>a+b,0));
 if(String(got)!==String(P))throw Error([P,got]);
};
let n=0;const base=[2,3,5,7,11,13,17,19,23,29];
for(let mask=1;mask<1<<base.length;mask++){let p=base.filter((v,i)=>(mask>>i)&1);if(p.length>=2){test(p);n++;}}
console.log(n);
