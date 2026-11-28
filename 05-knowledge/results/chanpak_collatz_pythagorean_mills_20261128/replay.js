
const F=n=>n===0n?0n:F(n>>1n)+((n&1n)?0n:(n>>1n)+((n>>1n)&1n));
const lower=j=>1280n*j*j+68n*j-65n+29n*(F(j-1n)+F(j)+j+(j&1n));
const table=[[3,2,1,4],[3,5,1,2],[1,5,3,2],[1,2,3,5]];
function isqrt(n){if(n<2n)return n;let x=1n<<BigInt(Math.ceil(n.toString(2).length/2));for(;;){let y=(x+n/x)>>1n;if(y>=x)return x;x=y;}}
const pick=(N,r)=>{
 const j0=isqrt((N+65n)/1280n)+1n,t=(j0+14n)/16n;
 const residue=Number((BigInt(r)-58n*F(t))&7n);
 const j=16n*t+BigInt(table[Number(t&3n)][(residue-1)/2]);
 const L=lower(j),delta=L+2n-N;
 if(!(N<L && Number(L&7n)===r && delta*delta<2560000n*N))throw Error('selector');
 return [j,L];
};
function triple(h){return [h,(h*h-1n)/2n,(h*h+1n)/2n];}
const v2=n=>{let v=0;while(!(n&1n)){v++;n>>=1n;}return v;};
for(let t=0n;t<32n;t++)for(let r of [1,3,5,7]){const j=16n*t+BigInt(table[Number(t&3n)][(r-1)/2]);if(((lower(j)-58n*F(t))&7n)!==BigInt(r))throw Error('table');}
for(let h of [1341n,2413139851n]){
  const [A,B,C]=triple(h);if(A*A+B*B!==C*C||(h+1n)**3n-h**3n!==3n*(B+C)+3n*A+1n)throw Error('triple');
}
for(let a=1n;a<=30n;a++){
 let x=(1n<<a)-1n;for(let t=0n;t<a;t++){if(!(x&1n))throw Error('started descent early');x=(3n*x+1n)/2n;}
 if(x!==3n**a-1n||v2(x)!==(a&1n?1:2+v2(a)))throw Error('carry');
}
const h=2413139851n,N=h**3n;
for(let r of [1,3,5,7]){let [j,L]=pick(N,r);if(!(L+3n<(h+1n)**3n))throw Error('shell'); console.log(r,j.toString(),L.toString(),(L+2n).toString());}
