"""Shorten the labels of a result list by removing what they repeat.

A dataset label is assembled from its provenance: the root of the lineage, the
blocks it crossed and the files of each step.  Each piece is useful on its own,
but a single option accumulated the same name several times -- the origin and
the stored title are both written from that lineage -- and reached 400
characters, where the part that tells two options apart is no longer visible.

Only the text changes here.  The option's value, and therefore every link that
depends on it, remains the artifact's path.  Nothing is read from disk and no
piece of information is invented: a segment is dropped only when another
segment of the same option already carries its words, or when it is present in
every option of the list and so tells them apart from nothing.  If shortening
would make two options read alike, the list keeps its original labels.
"""
import re

SEPARATORS = (' — ', ' → ', ' · ')
PATTERN = re.compile('|'.join(re.escape(separator) for separator in SEPARATORS))
# The same separators, kept in the result, for splitting a label into the
# pieces it was written from without losing how they were joined.
SPLIT = re.compile('(' + '|'.join(re.escape(separator) for separator in SEPARATORS) + ')')


def _tokens(segment):
    # Letters and digits, so an accented word stays one word and the
    # underscores of a file name separate its parts.
    return frozenset(re.findall(r'[^\W_]+', segment.casefold()))


def _segments(label):
    parts = []
    for piece in PATTERN.split(label or ''):
        piece = piece.strip()
        if piece.lower().endswith('.csv'):
            piece = piece[:-4]
        if piece and piece not in parts:
            parts.append(piece)
    kept = []
    for index, piece in enumerate(parts):
        words = _tokens(piece)
        if not words:
            continue
        # A longer segment that already contains these words says the same and
        # more, as a file name does for the block and the code it was built
        # from. Between segments with the same words, the first one stays.
        if any(other != index and words <= _tokens(parts[other]) and
               (words != _tokens(parts[other]) or other < index)
               for other in range(len(parts)) if _tokens(parts[other])):
            continue
        kept.append(piece)
    return kept


# How an analysis names the similarity it was built from. The graph block
# writes this into the stored title, so it travels with the result and reaches
# the reader in the language of the run that produced it. Listing the words
# here lets the presentation write them again in the reader's own language
# without touching the file names and identifiers beside them.
SIMILARITY = 'similaridade '
READY = SIMILARITY + 'pronta'


def analysis_parts(label):
    """A composed label in parts: ours to translate, the reader's to keep.

    A segment is ours only when it is one of the few phrases the graph block
    writes itself. Everything else is a file name, a block name or an
    identifier, and is marked as the reader's so that no catalog reaches it.
    """
    from .i18n import Data
    parts = []
    # The separators are kept as they were written: a label and the lineage
    # behind it do not use the same one, and neither is ours to change.
    for index, piece in enumerate(SPLIT.split(label or '')):
        if index % 2:
            parts.append(Data(piece))
            continue
        ours = piece == READY or (piece.startswith(SIMILARITY) and
                                  ' ' not in piece[len(SIMILARITY):])
        parts.append(piece if ours else Data(piece))
    return parts


def compact(labels):
    """One short label per option, in the order they were given."""
    labels = list(labels)
    retained = [_segments(label) for label in labels]
    if len(labels) > 1:
        common = set.intersection(*[set(parts) for parts in retained]) if retained else set()
        reduced = [[piece for piece in parts if piece not in common] for parts in retained]
        # A list whose options are all written alike has nothing to remove.
        if all(parts for parts in reduced):
            retained = reduced
    result = [' · '.join(parts) if parts else label for parts, label in zip(retained, labels)]
    seen = {}
    for index, text in enumerate(result):
        seen.setdefault(text, []).append(index)
    for text, positions in seen.items():
        if len(positions) > 1:
            # Shorter is worthless if it no longer tells the options apart.
            for index in positions:
                result[index] = labels[index]
    return result
