function pop(x){let k=0;while(x){x&=x-1;k++}return k}
function parbig(x){let k=0;while(x){x&=x-1n;k^=1}return k}
function choose(n,k){let a=1;for(let j=1;j<=k;j++)a=a*(n-j+1)/j;return a}
function check(m){
 let h=Math.floor((m-1)/4),U=[];for(let x=1;x<1<<m;x++)if(pop(x)%2===0&&pop(x)<=2*h)U.push(x);
 let piv=new Map,coords=0,rows=U.map(()=>0n),tests=0;
 for(let i=0;i<m;i++)for(let j=i+1;j<m;j++){
  let pair=(1<<i)|(1<<j),T=[];for(let x=1;x<1<<m;x++)if((x&pair)===pair&&pop(x)>=3)T.push(x);
  let L=U.map((u,k)=>{let w=0n;if(pop(u&pair)===1)for(let s=0;s<T.length;s++)if((T[s]&u)===u)w|=1n<<BigInt(s);rows[k]|=w<<BigInt(coords);return w});
  coords+=T.length;
  for(let a=0;a<L.length;a++)for(let b=a;b<L.length;b++){if(parbig(L[a]&L[b]))throw Error("shear");tests++;}
 }
 let rank=0;for(let w of rows){while(w){let z=w.toString(2).length-1;if(piv.has(z))w^=piv.get(z);else{piv.set(z,w);rank++;break}}}
 if(rank!==U.length-h)throw Error("rank");
 let normal=0;for(let i=0;i<U.length;i++)for(let j=i;j<U.length;j++){let a=U[i],b=U[j],v=a|b,w=pop(a&b)%2;let c=0;if(w)for(let T=0;T<1<<m;T++)if(pop(T)>=3&&(T&v)===v)c^=1;if(c)throw Error("symplectic");normal++;}
 return {m,h,generators:U.length,rank,coords,tests,normal};
}
let out=[];for(let m=5;m<=9;m++)out.push(check(m));console.log(out);