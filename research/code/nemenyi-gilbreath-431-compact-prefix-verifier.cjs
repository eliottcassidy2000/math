function readCertificate(cert){
 const M=cert.candidateUpperCap,K=cert.halfGapCount,D=cert.requiredDepth,cut=cert.cutoff,drop=cert.excludedComposite;
 const mask=Uint8Array.from(cert.rankMaskHex.match(/../g),x=>parseInt(x,16)),bits=Uint8Array.from(cert.parityValuesHex.match(/../g),x=>parseInt(x,16));
 let label=new Int8Array(K+1).fill(-1),cnt=0;label[0]=(cert.anchor>>1)&1;for(let i=1;i<=K;i++)if(mask[i>>3]>>(i&7)&1){label[i]=bits[cnt>>3]>>(cnt&7)&1;cnt++}if(cnt!==cert.retainedParityBits)throw Error("mask");
 let f=new Uint8Array(M+1);for(let q=3;q<=cut;q+=2)if(!f[q])for(let x=q*q;x<=M;x+=2*q)f[x]=1;
 let c=[];for(let x=3;x<=M;x+=2)if(!f[x]&&x!==drop)c.push(x);if(c[0]!==cert.anchor)throw Error("anchor");
 let E=new Int32Array(K+2),L=new Int32Array(K+2),one=new Int32Array(c.length+1);for(let j=0;j<c.length;j++)one[j+1]=one[j]+((c[j]>>1)&1);
 for(let i=1,j=0;i<=K;i++){do{j++}while(j<c.length&&label[i]>=0&&((c[j]>>1)&1)!==label[i]);if(j>=c.length)throw Error("E");E[i]=j}
 for(let i=K,j=L[K+1]=c.length;i>=0;i--){do{j--}while(j>=0&&label[i]>=0&&((c[j]>>1)&1)!==label[i]);if(j<0)throw Error("L");L[i]=j}
 for(let i=1;i<=K;i++)if(label[i]<0){let u=one[L[i]+1]-one[E[i]],n=L[i]-E[i]+1;if(u!==0&&u!==n)throw Error("undetermined omitted bit");label[i]=+(u>0)}
 let needed=0,flex=0;for(let i=1;i<=K;i++){let lo=E[i-1]+1,hi=L[i+1]-1,u=one[hi+1]-one[lo],n=hi-lo+1,opp=label[i]?n-u:u;let kept=(mask[i>>3]>>(i&7))&1;if(!!opp!==!!kept)throw Error("not minimal");needed+=+(opp>0);flex+=+(E[i]<L[i])}
 return {c,E,L,label,K,D,needed,flex}
}
function verifySeed(a){
 const {c,E,L,label,K,D}=a;let states=[{j:0,m:new Set([""])}],par=new Uint8Array(D+1),npar=new Uint8Array(D+1),scratch=new Uint16Array(D+1),count=0,peak=1,merges=0,folds=0;
 for(let i=1;i<=K;i++){let len=Math.min(i,D+1);npar[0]=label[i]^label[i-1];for(let r=1;r<len;r++)npar[r]=npar[r-1]^par[r-1];
 let next=[];for(let j=E[i];j<=L[i];j++)if(((c[j]>>1)&1)===label[i])next.push({j,m:new Set()});let start=0,ns=0;
 for(let st of states){while(start<next.length&&next[start].j<=st.j)start++;for(let z=start;z<next.length;z++){let a=next[z],g=(c[a.j]-c[st.j])/2;if(g>65535)throw Error("overflow");
 for(let key of st.m){count++;let h=g,last=h>1?1:0;scratch[0]=h;folds++;
 for(let r=1;r<len;r++){if(r-1>=key.length&&h<=1)break;h=Math.abs(h-(r-1<key.length?key.charCodeAt(r-1):par[r-1]));scratch[r]=h;folds++;if(h>1)last=r+1}
 if(last===len)throw Error("bad apex at "+i+": "+h);
 let v=last?String.fromCharCode.apply(null,scratch.subarray(0,last)):"";if(a.m.has(v))merges++;else{a.m.add(v);ns++}
 }}}
 states=next.filter(a=>a.m.size);if(!ns)throw Error("empty");peak=Math.max(peak,ns);[par,npar]=[npar,par]
 }
 return {count,peak,merges,folds,final:states.reduce((s,a)=>s+a.m.size,0),needed:a.needed,flex:a.flex}
}
const fs=require("fs"),cert=JSON.parse(fs.readFileSync(process.argv[2],"utf8"));
console.log(verifySeed(readCertificate(cert)));
