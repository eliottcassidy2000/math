const prime=[];for(let p=2;prime.length<240;p++)if(!prime.some(q=>q*q<=p&&p%q===0))prime.push(p);
function parityPoly(w){
 w=[...w].sort((a,b)=>a-b);
 let prefix=1n, H=1n;
 for(const v of w){H^=prefix;prefix^=prefix<<BigInt(v);}
 return H;
}
function bit(H,c){
 let le=0,L=0;
 for(let j=0;j<c;j++){le^=Number(H>>BigInt(j)&1n);L^=le;}
 return L;
}
let tested=0,maxOffset=0;
for(let n=8;n<=240;n++){
 const basis=prime.slice(0,n), tail=basis.slice(3), S=basis.reduce((a,b)=>a+b,0);
 let part=0, y=0;for(const p of tail){part+=p;if(part>=S/2){y=p;break;}}
 const b=30*Math.max(2,Math.ceil(y/60)),a=b-30;
 const A=[...tail,a,a,2*b],B=[...tail,2*a,b,b],w=tail.filter(v=>v<2*b), U=w.reduce((l,v)=>l+v,0)+2*a+2*b;
 const d=U-Math.max(2*a,b,...w), c=d-1, G1=parityPoly(A),G2=parityPoly(B);
 if((G1^G2).toString(2).length!==d+1||(bit(G1,c)^bit(G2,c))!==1)throw Error(String(n));
 maxOffset=Math.max(maxOffset,Math.abs(c-S/2)/basis[n-1]);tested++;
}
console.log({tested,maxOffset});
