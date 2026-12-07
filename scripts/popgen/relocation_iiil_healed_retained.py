import re,subprocess,sys
TELO=re.compile(r"(TTAGGC){2}|(GCCTAA){2}")
COMP=str.maketrans("ACGTN","TGCAN")
rc=lambda s:s.translate(COMP)[::-1]
sites={'I-L.3':'I:15131','III-R.2':'III:9617956','V-R.2':'V:10790424','X-L.2':'X:46697','X-L.3':'X:25122','X-R.2':'X:11282346'}
iso,bam=sys.argv[1],sys.argv[2]
for sid,s in sites.items():
    c,p=s.split(':'); p=int(p)
    out=subprocess.run(['samtools','view','-F','0x904',bam,f'{c}:{p-60}-{p+60}'],capture_output=True,text=True).stdout
    for l in out.splitlines():
        f=l.split('\t'); cg=f[5]; seq=f[9]
        m=re.match(r'^(\d+)S',cg); m2=re.search(r'(\d+)S$',cg)
        if m and int(m.group(1))>=12 and TELO.search(seq[:int(m.group(1))]):
            print(iso,sid,f[4],seq[int(m.group(1)):]); 
        elif m2 and int(m2.group(1))>=12 and TELO.search(seq[-int(m2.group(1)):]):
            print(iso,sid,f[4],rc(seq[:-int(m2.group(1))]))
