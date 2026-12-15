function test(P,e,l,u0){
 const p=BigInt(P),pe=p**BigInt(e);let h=0,r=2n**BigInt(l);while((r-1n)%p**BigInt(h+1)===0n)h++;
 const wanted=e+(P===5?1:0)+h,K=wanted+1,pk=p**BigInt(K),M=pk*pe,u=BigInt(u0);
 const w=x=>4n*(1n+pe*x)*(2n+pe*x)*x*x;
 let v=(p-u%p)%p;
 for(let j=1;j<K;j++){let a=p**BigInt(j),b=a*p;for(let z=0n;z<p;z++)if((w(v+a*z)-w(u))%b===0n){v+=a*z;break;}}
 if((w(v)-w(u))%pk!==0n)throw Error("companion");
 function later(x){let y=1n+pe*x;for(let j=0;j<l;j++)y=y*y%M;return w((y-1n)/pe);}
 const diff=later(u)-later(v),at=p**BigInt(wanted);if(diff%at!==0n||diff%(p*at)===0n)throw Error([P,e,l,u0,wanted,String(diff)]);
}
let n=0;for(const [p,e,lags] of [[3,1,[1,2,3,6,12,18]],[5,1,[1,2,4,8,20,100]],[17,1,[1,7,8,16,136]],[641,1,[1,32,63,64,128,40960]],[5,2,[1,4,20]]])for(const l of lags)for(const u of [1,2]){test(p,e,l,u);n++;}console.log(n+" exact lag comparisons");
