# Bounds on Nash equilibria in five-player binary games

**twinheterodox**<br>
Prepared with Codex

[Read the paper (PDF)](output/pdf/five-player-nash-bounds.pdf) · [LaTeX source](paper/five-player-nash-bounds.tex) · [Download the version 1 certificate](output/supplements/five-player-nash-certificate-v1.zip?raw=true)

How many Nash equilibria can a game have when five players each choose between two actions? For generic games, we prove that the maximum is at least **191** and at most **275**, improving the previous bounds of 185 and 279. The lower bound comes from an explicit integer payoff table. The upper bound applies to every generic five-player binary game. The exact maximum remains open.

The certificate gives 191 distinct regular equilibria for the exhibited game. Its five verification programs use only the Python standard library. A separate audit checker establishes the exact totals of 189 and 181 for the two comparison games.

[Build and verification instructions](README.txt) · [Certificate guide and expected counts](checks/README.txt) · [Independent comparison checker](review/check_comparison_totals.py) · [Audit scope](review/verification.txt)
