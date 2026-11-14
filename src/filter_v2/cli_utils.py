"""
Command-line parsing helpers shared by main.py and analyze.py.

List options accept values separated by spaces or commas, and the option may be repeated:
    --iou-threshold 0.5 0.75   --iou-threshold=0.5,0.75   --iou-threshold=0.5 --iou-threshold=0.75

Start windows (LOWER, UPPER pairs in hours) additionally accept:
    --start-window-hours -12 36                       (one pair, space separated; repeat the option for more)
    --start-window-hours='(-12,36),(-24,24)'          (parenthesized pairs; quote them in bash)
    --start-window-hours='[(-12,36),(-24,24)]'        (bracketed list of pairs; quote them in bash)
    --start-window-hours=-12:36,-24:24                (colon pairs; use '=' when the first value is negative)
"""
import re

_NUMBER = r'[-+]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][-+]?\d+)?'
_PAIR_PAREN = re.compile(rf'\(\s*({_NUMBER})\s*,\s*({_NUMBER})\s*\)')
_PAIR_COLON = re.compile(rf'^\s*({_NUMBER})\s*:\s*({_NUMBER})\s*$')


def _hours(text):
    # Whole numbers stay ints so configs/indexes show -12 rather than -12.0
    value = float(text)
    return int(value) if value.is_integer() else value


def default_note(value):
    """
    Get help text showing a default for options whose argparse default is None (needed for repeatable options).
    The zero-width '%(default).0s' placeholder stops ArgumentDefaultsHelpFormatter from appending "(default: None)".

    Args:
        value: Default value to show.

    Returns:
        str: Help text suffix.
    """
    return f' (default: {value})%(default).0s'


def parse_number_list(groups, cast, option):
    """
    Flatten the values given for a list option (possibly repeated, space and/or comma separated) and convert them.

    Args:
        groups (list): Values per occurrence of the option (list of lists of strings), as collected by argparse
         with action='extend' or 'append'.
        cast (callable): Conversion applied to each value (e.g. float, int).
        option (str): Option name (used in error messages).

    Raises:
        ValueError: Occurs when a value cannot be converted.

    Returns:
        list: Converted values in the given order.
    """
    values = []
    for token in groups:
        for part in str(token).split(','):
            part = part.strip()
            if not part:
                continue
            try:
                values.append(cast(part))
            except ValueError:
                raise ValueError(f'{option}: invalid value {part!r}')
    return values


def parse_start_windows(groups, option='--start-window-hours'):
    """
    Parse start windows given in any of the supported formats (see module docstring).

    Args:
        groups (list): Values per occurrence of the option (list of lists of strings), as collected by argparse
         with action='append' and nargs='+'.
        option (str, optional): Option name (used in error messages). Defaults to '--start-window-hours'.

    Raises:
        ValueError: Occurs when a value cannot be parsed or a window has LOWER > UPPER.

    Returns:
        list: List of (lower, upper) tuples (ints for whole numbers, floats otherwise).
    """
    windows = []
    for tokens in groups:
        # Space-separated pair: --start-window-hours -12 36
        if len(tokens) == 2 and all(re.fullmatch(_NUMBER, t.strip()) for t in tokens):
            windows.append((_hours(tokens[0]), _hours(tokens[1])))
            continue

        text = ' '.join(tokens)
        pairs = _PAIR_PAREN.findall(text)
        if pairs:
            # Parenthesized pairs, optionally inside brackets; nothing else may be left over
            leftover = _PAIR_PAREN.sub('', text)
            if re.sub(r'[\s,\[\]]', '', leftover):
                raise ValueError(f'{option}: could not parse {text!r}')
        else:
            # Colon pairs: -12:36,-24:24
            pairs = []
            for part in text.replace(' ', ',').split(','):
                if not part:
                    continue
                match = _PAIR_COLON.match(part)
                if not match:
                    raise ValueError(f'{option}: could not parse {text!r} (expected e.g. -12:36 or (-12,36))')
                pairs.append(match.groups())
        windows.extend((_hours(lo), _hours(hi)) for lo, hi in pairs)

    for lo, hi in windows:
        if lo > hi:
            raise ValueError(f'{option}: lower bound {lo:g} is greater than upper bound {hi:g}')
    return windows
