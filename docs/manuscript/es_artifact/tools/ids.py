import json,re,sys
def top_ids(path):
    raw=json.load(open(path)); d=json.JSONDecoder().raw_decode(raw[1]["text"])[0]; data=d['data']; xml=data['xml']
    ids=[];depth=0;prefix=None
    for m in re.finditer(r"<(/?)(\w+)([^>]*?)(/?)>",xml):
        close,tag,attrs,selfc=m.groups()
        if tag=='doc': continue
        if close: depth-=1; continue
        idm=re.search(r"\bid='([^']+)'",attrs); full=None
        if idm:
            i=idm.group(1)
            if not i.startswith('.'): prefix=i.split('.')[0]; full=i
            else: full=prefix+i
        if depth==0 and full and tag!='gap': ids.append(full)
        if not selfc: depth+=1
    return ids,data.get('complete'),data.get('next')
ids,c,n=top_ids(sys.argv[1]); print(len(ids),c,n,ids[:3],ids[-2:])
json.dump(ids,open(sys.argv[2],'w'))
