import re

with open("lga251.gb", "r") as f:
    content = f.read()

# Find gene="ccrA" or "ccrB" and their corresponding /translation="..."
# re.DOTALL ensures it captures the translation even if it spans multiple lines in the GB file
matches = re.findall(r'/gene="(ccr[AB])".*?/translation="([^"]+)"', content, re.DOTALL)

for gene, translation in matches:
    translation = re.sub(r'\s+', '', translation) # remove any whitespace/newlines
    print(f">{gene}")
    print(translation)
