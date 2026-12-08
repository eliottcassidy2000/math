const ck=(x)=>{if(!x)throw Error("check failed")};
const pop=x=>x.toString(2).replace(/0/g,"").length;
const rows=[4,2,1].map(b=>Array.from({length:b},(_,i)=>2*pop(b+i)-1));
ck(JSON.stringify(rows)==="[[1,3,3,5],[1,3],[1]]");
function words(n,arcs){const out=[];function rec(P,S){if(!S.length){out.push(P);return}for(const a of S)if(!P.length||arcs(P.at(-1),a))rec([...P,a],S.filter(b=>a!==b));}rec([],Array.from({length:n},(_,i)=>i));return out;}
for(let n=4;n<=8;n++)for(let j=2;j<=n-2;j++){
 const N=n-1,A=(a,b)=>(a<b&&!(a===0&&b===N))||(a===N&&b===0);
 const B=(a,b)=>(a===j&&b===0)||A(a,b);
 const C=(a,b)=>B(a,b)&&!(a===0&&b===j);
 const X=words(n,A),Y=words(n,B),Z=words(n,C);
 const add=2**(j-1)-Number(j===n-2),loss=2**(n-2-j);
 ck(X.length===1+2**(n-2)&&Y.length===X.length+add&&Z.length===X.length+add-loss);
 if(n===6&&j===3)console.log({rows,original:X.length,doubled:Y.length,flipped:Z.length,added:Y.filter(w=>!X.some(v=>String(v)===String(w)))});
}