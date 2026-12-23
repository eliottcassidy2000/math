#include <bits/stdc++.h>
#include <omp.h>
using namespace std;using U=__uint128_t;const U FULL=~(U)0;
inline U prefix(U v){v^=v<<1;v^=v<<2;v^=v<<4;v^=v<<8;v^=v<<16;v^=v<<32;v^=v<<64;return v;}
struct W{U lo,hi;};inline W complement(W w){return {~w.lo,~w.hi};}
inline bool extend(W a,W b,W &c){U l=a.lo|b.lo,h=a.hi|b.hi; U z=l^h;if(__builtin_parityll((uint64_t)z^(uint64_t)(z>>64)))return false;U lo=prefix(l),hi=prefix(h);U carry=lo>>127;if(carry)hi=~hi;assert(!(hi>>127));c={lo<<1,(hi<<1)|carry};return true;}
struct Seed{U a,b;string word;int len;};vector<Seed> seeds;string path128;int LOWER=1800,UPPER=1850;uint64_t terminal=0;
void walk128(U a,U b,int p,int d){U f=prefix(a|b);if(f>>127){terminal++;if(d>=LOWER&&d<UPPER)seeds.push_back({a,b,path128.substr(0,d),d});return;}
 U c=f<<1;bool doubles=p<128&&((c^(c>>p))&(FULL>>p));if((int)path128.size()<=d)path128.resize(d+1);
 path128[d]='0';walk128(b,c,doubles?p*2:p,d+1);if(!doubles){path128[d]='1';walk128(b,~c,p,d+1);}}
struct Frame{W a,b,c;unsigned stage;};
struct Result{uint64_t nodes=0,leaves=0;int depth=0,ties=0;bool done=true;string word;};
Result walk256(Seed s,uint64_t cap){
 W a={s.a,s.a},b={s.b,s.b},c;assert(extend(a,b,c));vector<Frame> st;st.reserve(25000);st.push_back({b,c,{},0});string path;Result r;
 while(!st.empty()){
  int d=st.size()-1;Frame &f=st.back();
  if(f.stage==0){r.nodes++;if(d>r.depth){r.depth=d;r.ties=0;r.word=path.substr(0,d);}if(d==r.depth)r.ties++;
   if(r.nodes>=cap||d>=200000){r.done=false;break;}
   if(!extend(f.a,f.b,f.c)){r.leaves++;st.pop_back();continue;}f.stage=1;
   if((int)path.size()<=d)path.resize(d+1);
   path[d]='0';W b=f.b,c=f.c;st.push_back({b,c,{},0});
  }else if(f.stage==1){f.stage=2;path[d]='1';W b=f.b,c=complement(f.c);st.push_back({b,c,{},0});}
  else st.pop_back();
 }
 return r;
}

struct Task{W a,b;string pre;};vector<Task> tasks;uint64_t topnodes=0,topleaves=0;int depthcap;
void split(W a,W b,int d,string &w){if(d==depthcap){tasks.push_back({a,b,w});return;}topnodes++;W c;if(!extend(a,b,c)){topleaves++;return;}w.push_back('0');split(b,c,d+1,w);w.back()='1';split(b,complement(c),d+1,w);w.pop_back();}
void ws(ofstream&f,string const&s){size_t n=s.size();f.write((char*)&n,sizeof n);f.write(s.data(),n);}
void rs(ifstream&f,string&s){size_t n;f.read((char*)&n,sizeof n);s.resize(n);f.read(s.data(),n);}
Result taskwalk(Task const&t,int id,uint64_t budget,string dir){
 string fn=dir+"/"+to_string(id);Result r;vector<Frame> st;string path;int status=0;
 {ifstream in(fn+".done");if(in>>r.nodes>>r.leaves>>r.depth>>r.ties){r.done=true;ifstream w(fn+".word");w>>r.word;return r;}}
 {ifstream f(fn+".chk",ios::binary);if(f){f.read((char*)&r.nodes,sizeof r.nodes);f.read((char*)&r.leaves,sizeof r.leaves);f.read((char*)&r.depth,sizeof r.depth);f.read((char*)&r.ties,sizeof r.ties);rs(f,path);rs(f,r.word);size_t n;f.read((char*)&n,sizeof n);st.resize(n);f.read((char*)st.data(),n*sizeof(Frame));assert(f);status=1;}}
 if(!status)st.push_back({t.a,t.b,{},0});
 uint64_t limit=r.nodes+budget;
 while(!st.empty()){
  int d=st.size()-1;Frame &f=st.back();
  if(f.stage==0){
   if(r.nodes>=limit)break; // pause before counting current node
   r.nodes++;if(d>r.depth){r.depth=d;r.ties=0;r.word=path.substr(0,d);}if(d==r.depth)r.ties++;
   if(!extend(f.a,f.b,f.c)){r.leaves++;st.pop_back();continue;}f.stage=1;
   if((int)path.size()<=d)path.resize(d+1);
   path[d]='0';W b=f.b,c=f.c;st.push_back({b,c,{},0});
  }else if(f.stage==1){f.stage=2;path[d]='1';W b=f.b,c=complement(f.c);st.push_back({b,c,{},0});}
  else st.pop_back();
 }
 r.done=st.empty();
 if(r.done){ofstream f(fn+".done");f<<r.nodes<<" "<<r.leaves<<" "<<r.depth<<" "<<r.ties<<"\n";ofstream w(fn+".word");w<<r.word<<"\n";remove((fn+".chk").c_str());}
 else {ofstream f(fn+".tmp",ios::binary);f.write((char*)&r.nodes,sizeof r.nodes);f.write((char*)&r.leaves,sizeof r.leaves);f.write((char*)&r.depth,sizeof r.depth);f.write((char*)&r.ties,sizeof r.ties);ws(f,path);ws(f,r.word);size_t n=st.size();f.write((char*)&n,sizeof n);f.write((char*)st.data(),n*sizeof(Frame));f.close();rename((fn+".tmp").c_str(),(fn+".chk").c_str());}
 return r;
}

struct Q{int lo,hi,id,len,dep,task;};

bool even(W a,W b){U z=(a.lo|b.lo)^(a.hi|b.hi);return !__builtin_parityll((uint64_t)z^(uint64_t)(z>>64));}
string encode(Task t,string const&w,uint64_t& forced,uint64_t& two){W a=t.a,b=t.b,c;string out;forced=two=0;for(int i=0;i<(int)w.size();i++){assert(extend(a,b,c));W c1=complement(c);int z=w[i]=='1';if(i+1==(int)w.size()){out+=w[i];}else{bool l=even(b,c),r=even(b,c1);assert(z?r:l);if(l&&r){two++;out+=w[i];}else{forced++;assert(z==!l);}}a=b;b=z?c1:c;}
return out;}
string decode(Task t,string const&enc,int n){W a=t.a,b=t.b,c;string out;int q=0;for(int i=0;i<n;i++){assert(extend(a,b,c));W c1=complement(c);int z;if(i+1==n){assert(q<(int)enc.size());z=enc[q++]=='1';}else{bool l=even(b,c),r=even(b,c1);assert(l||r);if(l&&r){assert(q<(int)enc.size());z=enc[q++]=='1';}else z=!l;}out+=char('0'+z);a=b;b=z?c1:c;}assert(q==(int)enc.size());return out;}
int main(){vector<Q> qs={{1000,1500,31464,1149,2048,436},{0,500,48677,140,1024,146},{0,500,118043,293,1024,763},{500,1000,16360,860,1024,736},{500,1000,24659,860,1024,81},{500,1000,22674,874,1024,911}};
for(auto q:qs){LOWER=q.lo;UPPER=q.hi;seeds.clear();terminal=0;path128.clear();U alt=FULL/3;walk128(alt,alt,2,0);auto s=seeds[q.id];W a={s.a,s.a},b={s.b,s.b},c;assert(extend(a,b,c));tasks.clear();topnodes=0;topleaves=0;depthcap=q.dep;string pre;split(b,c,0,pre);auto t=tasks[q.task];string dir=q.id==31464?"/tmp/rule30-check31464-2048":"/tmp/rule30-check-"+to_string(q.lo)+"-"+to_string(q.hi)+"-"+to_string(q.id)+"-1024";string fn=dir+"/"+to_string(q.task)+".chk";ifstream f(fn,ios::binary);if(!f){cout<<"skip "<<q.id<<endl;continue;}Result r;string path;f.read((char*)&r.nodes,sizeof r.nodes);f.read((char*)&r.leaves,sizeof r.leaves);f.read((char*)&r.depth,sizeof r.depth);f.read((char*)&r.ties,sizeof r.ties);rs(f,path);rs(f,r.word);size_t n;f.read((char*)&n,sizeof n);path.resize(n-1);assert(f);
vector<string> e;for(auto w:{path,r.word}){uint64_t forced,two;string enc=encode(t,w,forced,two);assert(decode(t,enc,w.size())==w);e.push_back(enc);cout<<"root "<<q.id<<" nodes "<<r.nodes<<" "<<(w==path?"next":"best")<<" length "<<w.size()<<" forced "<<forced<<" two "<<two<<" bits "<<enc.size()<<" exact 1"<<endl;}size_t raw=0,enc=0;while(raw<min(path.size(),r.word.size())&&path[raw]==r.word[raw])raw++;while(enc<min(e[0].size(),e[1].size())&&e[0][enc]==e[1][enc])enc++;cout<<"common "<<q.id<<" raw "<<raw<<" coded "<<enc<<" total_bits "<<e[0].size()+e[1].size()-enc<<endl;
}}
