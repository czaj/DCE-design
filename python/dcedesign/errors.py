"""Errors of the package. Port of private/dd_err.m."""
from __future__ import annotations


class DceError(Exception):
    """An error with an identifier, as in the MATLAB toolbox.

    ``DceError('spec:rows', 'spec.rows is required.')`` has the identifier
    ``dce:spec:rows`` (attribute ``identifier``) and the message as its text.
    The identifiers are the contract with AGENTS.md: they are the same in both
    languages. The message is a full sentence that says what to do.
    """

    def __init__(self, ident: str, message: str, *args: object) -> None:
        if args:
            message = message % args
        self.identifier = ident if ident.startswith("dce:") else "dce:" + ident
        self.message = message
        super().__init__(message)

    def __str__(self) -> str:
        return self.message


def dd_err(ident: str, fmt: str, *args: object) -> None:
    """Raise ``DceError``; the message is ``fmt % args`` (printf style, as in MATLAB)."""
    raise DceError(ident, fmt % args if args else fmt)
