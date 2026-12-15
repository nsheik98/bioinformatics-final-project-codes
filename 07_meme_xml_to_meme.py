import re, sys
src, out, tag = sys.argv[1], sys.argv[2], sys.argv[3]
x = open(src).read()
bg = re.search(r'<background_frequencies.*?</background_frequencies>', x, re.S).group(0)
b = dict(re.findall(r'letter_id="([ACGT])">([\d.eE+-]+)<', bg))
lines = ["MEME version 4", "", "ALPHABET= ACGT", "", "strands: +", "",
         "Background letter frequencies", " ".join(f"{k} {float(b[k]):.3f}" for k in "ACGT"), ""]
for m in re.split(r'<motif id=', x)[1:]:
    a = dict(re.findall(r'(\w+)="([^"]*)"', m.split('>')[0]))
    prob = m.split('<probabilities>')[1].split('</probabilities>')[0]
    rows = re.findall(r'<alphabet_array>(.*?)</alphabet_array>', prob, re.S)
    lines += [f"MOTIF {tag}_{a['alt']} {a['name']}", "",
              f"letter-probability matrix: alength= 4 w= {a['width']} nsites= {a['sites']} E= {a['e_value']}"]
    for r in rows:
        v = dict(re.findall(r'letter_id="([ACGT])">([\d.eE+-]+)<', r))
        lines.append("  " + "  ".join(f"{float(v[k]):.6f}" for k in "ACGT"))
    lines.append("")
open(out, "w").write("\n".join(lines))
print(out, x.count('<motif id='), "motifs")
