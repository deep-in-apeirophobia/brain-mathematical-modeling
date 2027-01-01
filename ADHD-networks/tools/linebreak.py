"""Put a line break at every switch between Persian and Latin (text or LaTeX commands) so each
source line has one writing direction. Output is unchanged: an existing space becomes a newline,
and where there was no space the break is written as `%` + newline."""
import sys
import unicodedata

OPENERS = set('~(«“')       # always start the next run
ARG_OPENERS = set('{[')          # start the next run only after a space (else: a command's argument)


def kind(ch):
    o = ord(ch)
    if ch == '‌':                       # ZWNJ lives inside Persian words
        return 'P'
    if 0x0600 <= o <= 0x06FF or 0xFB50 <= o <= 0xFDFF or 0xFE70 <= o <= 0xFEFF:
        if ch in '،؛؟٫٬':   # Persian comma, semicolon, question mark
            return 'N'
        return 'P' if unicodedata.category(ch).startswith('L') else 'N'
    if ch == '\\' or (unicodedata.category(ch).startswith('L')):
        return 'L'
    return 'N'


def split_line(line):
    if line.lstrip().startswith('%'):
        return line
    kinds = [kind(c) for c in line]
    if 'P' not in kinds or 'L' not in kinds:
        return line
    out = []
    prev_strong, prev_idx = None, -1
    cursor = 0
    for i, k in enumerate(kinds):
        if k == 'N':
            continue
        if prev_strong is not None and k != prev_strong:
            gap = line[prev_idx + 1:i]
            base = prev_idx + 1
            # where the next run starts: the first opener in the gap, else the gap's end
            def opens(j, c):
                if c in OPENERS:
                    return True
                return c in ARG_OPENERS and j > 0 and gap[j - 1] == ' '
            start = next((base + j for j, c in enumerate(gap) if opens(j, c)), i)
            spaces = [base + j for j, c in enumerate(gap) if c == ' ']
            before = [q for q in spaces if q < start]
            if before:                               # turn the space nearest the run into a newline
                q = before[-1]
                out.append(line[cursor:q].rstrip(' '))
                cursor = q + 1
            elif spaces:                             # space after an opener, e.g. "( text"
                q = spaces[0]
                out.append(line[cursor:q].rstrip(' '))
                cursor = q + 1
            else:
                out.append(line[cursor:start] + '%')
                cursor = start
        prev_strong, prev_idx = k, i
    out.append(line[cursor:])
    return '\n'.join(seg for seg in out)


def main(path):
    text = open(path).read()
    head, sep, body = text.partition('\\begin{document}')
    # the preamble holds only the title block in Persian; transform it too, line by line
    new = '\n'.join(split_line(l) for l in head.split('\n')) + sep + \
          '\n'.join(split_line(l) for l in body.split('\n'))
    open(path, 'w').write(new)


if __name__ == '__main__':
    main(sys.argv[1])
