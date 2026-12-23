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

uint64_t calls=0;
bool reach(W a,W b,int rem){calls++;if(!rem)return true;W c;if(!extend(a,b,c))return false;return reach(b,c,rem-1)||reach(b,complement(c),rem-1);}
struct RNode{W a,b;int rem;};
struct Search{RNode s[1026];int n=0,state=0;void start(W a,W b,int rem){n=1;state=0;s[0]={a,b,rem};}
 void step(){if(state)return;assert(n);calls++;auto x=s[--n];if(!x.rem){state=1;return;}W c;if(extend(x.a,x.b,c)){s[n++]={x.b,complement(c),x.rem-1};s[n++]={x.b,c,x.rem-1};}else if(!n)state=-1;}
};
int main(){LOWER=1000;UPPER=1500;walk128(FULL/3,FULL/3,2,0);auto s=seeds[31464];W a={s.a,s.a},b={s.b,s.b},c;assert(extend(a,b,c));depthcap=2048;string pre;split(b,c,0,pre);Task t=tasks[436];ifstream f("/tmp/rule30-436-pass3.chk",ios::binary);Result r;string path;f.read((char*)&r.nodes,sizeof r.nodes);f.read((char*)&r.leaves,sizeof r.leaves);f.read((char*)&r.depth,sizeof r.depth);f.read((char*)&r.ties,sizeof r.ties);rs(f,path);rs(f,r.word);assert(f);string w=r.word;
Search L,R;for(int H:{16,32,64,128,256,512}){a=t.a;b=t.b;calls=0;string enc;for(int j=0;j<(int)w.size();j++){assert(extend(a,b,c));int z=w[j]=='1';W oth=z?c:complement(c);int rem=min(H,(int)w.size()-j-1);if(reach(b,oth,rem))enc+=w[j];a=b;b=z?complement(c):c;}
uint64_t encwork=calls;calls=0;a=t.a;b=t.b;size_t p=0;for(int j=0;j<(int)w.size();j++){assert(extend(a,b,c));int rem=min(H,(int)w.size()-j-1);L.start(b,c,rem);R.start(b,complement(c),rem);while(L.state>=0&&R.state>=0&&!(L.state==1&&R.state==1)){L.step();if(L.state<0)break;R.step();}int z;if(L.state==1&&R.state==1){assert(p<enc.size());z=enc[p++]=='1';}else z=(L.state<0);assert(z==(w[j]=='1'));a=b;b=z?complement(c):c;}assert(p==enc.size());cout<<"H "<<H<<" raw "<<w.size()<<" bits "<<enc.size()<<" encoding_calls "<<encwork<<" decoding_calls "<<calls<<endl;}
}
