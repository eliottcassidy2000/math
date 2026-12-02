function check(ok){if(!ok)throw Error("replay failed");}
function perms(n){let all=[];function f(a,left){if(!left){all.push(a);return;}for(let j=0;j<n;j++)if(left>>j&1)f([...a,j],left^(1<<j));}f([],2**n-1);return all;}
function fac(n){let p=1n;for(let j=2;j<=n;j++)p*=BigInt(j);return p;}
function C(n,k){return k<0||n<k?0n:fac(n)/fac(k)/fac(n-k);}
function exact(n){let a=fac(n);for(let m=1;2*m<n;m++)for(let r=1;r<=m;r++)a+=fac(n-2*m)*(2n**BigInt(r))*C(m-1,r-1)*C(n-2*m,r);return a;}
for(let n=2;n<=6;n++){
  const pp=perms(n), pairs=[], map=new Map(), masks=[];
  for(let i=0;i<n;i++)for(let j=i+2;j<n;j++)pairs.push([i,j]);
  const N=2**pairs.length;
  for(let m=0;m<N;m++){
    const a=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>i<j?1:0));
    pairs.forEach(([i,j],k)=>{if(m>>k&1){a[i][j]=0;a[j][i]=1;}});
    let H=0, canon=N;
    for(const p of pp){if(p.some((x,i)=>i>0&&!a[p[i-1]][x]))continue;
      H++;let v=0;pairs.forEach(([i,j],k)=>{if(!a[p[i]][p[j]])v+=2**k;});
      canon=Math.min(canon,v);
    }
    let e=map.get(canon);if(!e){e={H,K:0};map.set(canon,e);}check(e.H===H);e.K++;masks[m]=canon;
  }
  let s=0,sum=0,aPairs=0;
  for(const {H,K} of map.values()){check(H%K===0);s+=K*K;sum+=H*K;aPairs+=(H-K)*K;}
  check(BigInt(sum)*(2n**BigInt(n-1))===BigInt(N)*exact(n));
  let cross=0;
  for(const [m,{K}] of map){let rev=0;pairs.forEach(([i,j],k)=>{const q=pairs.findIndex(([x,y])=>x===n-1-j&&y===n-1-i);if(m>>k&1)rev+=2**q;});const other=masks[rev];if(m<other){check(K===map.get(other).K);cross+=2*K*K;}}
  console.log({n,classes:map.size,tilings:N,sumK2:s,sumKH:sum,aPairs,cross});
}
