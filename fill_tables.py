"""Print the LaTeX rows of the three tables from results/summary.json."""
import json,math,os
d=json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'results/summary.json')))
def p(v,e):
    k=-math.floor(math.log10(e))+1;s=round(e*10**k)
    if s==100:k-=1;s=10
    return f'${v:.{k}f}({s})$'
def ring():
    o=[]
    for N in('4','6','8','16','32','64'):
        r=d['thermal'][N];o.append(f'{N} & '+' & '.join(p(x['est'],x['se']) for x in r)+r' \\')
        if N in('16','32','64'):o.append('times & '+' & '.join(p(x['ref'],x['ref_se']) for x in r)+r' \\')
        if 'exact' in r[0]:o.append('exact & '+' & '.join(f"${x['exact']:.5f}$" for x in r)+r' \\')
    return '\n'.join(o)
def var():
    o=[]
    for N in('4','6','8','16','32','64'):
        r=d['thermal'][N];o.append(f"{N} & {r[2]['q']:.1f} & {max(x['max'] for x in r[1:]):.2f} & {r[2]['var_word']:.3f} & {r[2]['var_path']:.3f} & {1e6*r[0]['sec_word']:.0f} & {1e6*r[0]['sec_path']:.1f} \\\\")
    return '\n'.join(o)
def direct():
    o=[]
    for N in('4','6','8'):
        r=d['direct'][N];o.append(f'{N} & '+' & '.join(p(x['est'],x['se']) for x in r)+f" & {r[0]['closed']:.2f} \\\\")
        o.append('exact & '+' & '.join(f"${x['exact']:.7f}$" for x in r)+r' & \\')
    return '\n'.join(o)
if __name__=='__main__':print(ring(),var(),direct(),sep='\n\n')
