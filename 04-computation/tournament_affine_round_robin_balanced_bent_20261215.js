function get(f) {
 const N=f.length;let hit=0,E=0,s=f.reduce((t,x)=>t+x,0),hist={};
 for(let a=1;a<N;a++){let A=0;for(let x=0;x<N;x++)A+=f[x]*f[x^a];let b=(N+A)/4;hit+=b*(b-1)/2;E+=A*A;hist[A]=(hist[A]??0)+1;}
 const H=(N-1)*N*(N-4)/32+(N-2)*(s*s-N)/16+E/32;
 if(H!==hit)throw Error([H,hit]);return {hit,E,s,hist};
}
function parity(x){let p=0;while(x){x&=x-1;p^=1;}return p;}
let res=[];
for(let j=1;j<=5;j++){
 const Q=2**j,N=Q*Q,g=Array.from({length:N},(_,i)=>{const x=i%Q,y=i>>j;return y===0&&(x&1)===0?-1:1-2*parity(x&y);});
 const c=get(g),M=(N-1)*N*(N-2)/8,L=(N-1)*N*(N-4)/32-N*(N-2)/16;
 if(c.E!==6*Q**3||c.s!==0||c.hit!==L+3*Q**3/16)throw Error(c);
 const item={N,M,L,constructed:c};
 if(N<=16){let min=Infinity,w;for(let s=0;s<2**(N-1);s++){const C=get(g.map((_,i)=>1-2*(s>>i&1)));if(C.hit<min){min=C.hit;w=s;}}item.exact={min,w};}
 res.push(item);
}
console.log(res);
