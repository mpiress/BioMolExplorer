"""Concise interface diagnostics; full exceptions remain in private stage logs."""
import re


def close_dialog(page,dialog):
    """Close the requested window even if a notification is above it."""
    dialog.open=False
    page.update()


def readable_error(error,language='pt'):
    message = str(error or '').strip()
    # Older jobs can contain the EBI error page in the exception message.
    message = re.split(r'<!doctype\b|<html\b', message, maxsplit=1, flags=re.I)[0].strip()
    message = re.sub(r'^(?:RuntimeError|ValueError|Exception):\s*', '', message)
    if len(message) > 500:
        from biomolexplorer.i18n import RuntimeMessages
        message = message[:500].rstrip() + RuntimeMessages(language)('log.details')
    return message


def error_message(control, error, language, attribute='value'):
    """Show a failure in the language the reader chooses now.

    A failure reaches here as one string: a sentence of ours around the
    output the tool itself wrote. Protecting the whole of it, as the result
    views once did, keeps the tool's words intact but freezes ours in the
    language that raised them. Translating the whole of it is what the
    phrase catalogs are for: a sentence of ours is matched as a pattern and
    whatever fills its slots — the tool's name, its exit code, the lines it
    printed — is carried across untouched, while a message that is only the
    tool's own output matches nothing and so passes through as it came.

    Carried by ``runtime_message``, the text is written again whenever the
    reader changes language, like every other message of a worker.
    """
    from .localization import runtime_message
    return runtime_message(control, language, readable_error(error, language),
                           attribute=attribute)
