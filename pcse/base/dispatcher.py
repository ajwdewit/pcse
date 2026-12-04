# -*- coding: utf-8 -*-
# Copyright (c) 2004-2024 Wageningen Environmental Research, Wageningen-UR
# Allard de Wit (allard.dewit@wur.nl), March 2024
"""Signal dispatching for PCSE simulation objects.

This module wraps blinker (https://blinker.readthedocs.io) instead of
PyDispatcher. Blinker is actively maintained and its sender-filtered
dispatch is considerably lighter than PyDispatcher's.

Two semantic differences with the previous PyDispatcher implementation are
bridged here transparently for the rest of PCSE:

1. Blinker receivers are called as ``receiver(sender, **kwargs)`` and only
   receive keyword arguments, while PCSE sends and handles positional
   arguments (usually ``day``). The ``_pcse_args`` wrapper re-expands
   positional arguments at the receiver side.
2. PyDispatcher weakly references handlers (including bound methods) via its
   saferef machinery. Blinker with ``weak=True`` drops bare bound methods
   almost immediately, so handlers are connected with ``weak=False`` and stay
   connected until explicitly disconnected with ``_disconnect_signal()``.
   SimulationObjects that are deleted (e.g. at CROP_FINISH with
   crop_delete=True) should disconnect their handlers to avoid leaks.

Note on return values: PyDispatcher's ``send()`` returns a list of receiver
return values while blinker returns ``(receiver, return_value)`` tuples.
PCSE never uses the return value of a signal send.
"""
from blinker import Signal

import inspect

# Registry: one blinker.Signal per PCSE signal object (signals.crop_start, ...)
_signal_registry = {}


def _accepted_names(handler):
    """Return the set of argument names accepted by handler, or None for *args/**kwargs.

    Mirrors the keyword filtering of pydispatcher.robustapply: keyword
    arguments that are not in the handler's signature are dropped.
    """
    try:
        params = inspect.signature(handler).parameters
    except (TypeError, ValueError):
        return None
    accepted = set()
    for name, p in params.items():
        if p.kind in (p.POSITIONAL_OR_KEYWORD, p.KEYWORD_ONLY):
            accepted.add(name)
        elif p.kind is p.VAR_KEYWORD:
            return None
    return accepted


def _get_blinker_signal(signal):
    """Return the blinker.Signal corresponding to a PCSE signal object."""
    try:
        return _signal_registry[signal]
    except KeyError:
        sig = Signal(str(signal))
        _signal_registry[signal] = sig
        return sig


class DispatcherObject(object):
    """Class only defines the _send_signal() and _connect_signal() methods.

    This class is only to be inherited from, not to be used directly.
    """

    def _send_signal(self, signal, *args, **kwargs):
        """Send <signal> using the blinker module.

        The VariableKiosk of this SimulationObject is used as the sender of
        the signal. Additional arguments to the _send_signal() method are
        passed to the signal receivers.
        """

        self.logger.debug("Sent signal: %s", signal)
        sig = _get_blinker_signal(signal)
        sig.send(self.kiosk, _pcse_args=args, **kwargs)

    def _connect_signal(self, handler, signal):
        """Connect the handler to the signal using the blinker module.

        The handler will only react on signals that have the SimulationObjects
        VariableKiosk as sender. This ensure that different PCSE model instances
        in the same runtime environment will not react to each others signals.
        """

        def receiver(sender, _pcse_args=(), **kwargs):
            # PyDispatcher's robustapply silently dropped keyword arguments
            # that the handler does not accept (e.g. `day` sent with
            # CROP_START but ignored by WaterbalanceFD._on_CROP_START()).
            # Replicate that filtering here.
            accepted = _accepted_names(handler)
            if accepted is None:
                handler(*_pcse_args, **kwargs)
            else:
                kwargs = {k: v for k, v in kwargs.items() if k in accepted}
                handler(*_pcse_args, **kwargs)
        receiver._pcse_handler = handler
        _get_blinker_signal(signal).connect(receiver, sender=self.kiosk, weak=False)
        self.logger.debug("Connected handler '%s' to signal '%s'.", handler, signal)

    def _disconnect_signal(self, handler, signal):
        """Disconnect a previously connected handler from the given signal.

        With weak=False handlers stay connected until explicitly
        disconnected, so call this when a SimulationObject is deleted.
        """
        sig = _get_blinker_signal(signal)
        for receiver in list(sig._receivers.values()):
            # Depending on how blinker stored the receiver (plain reference
            # for weak=False, otherwise a weakref), the handler marker sits
            # on the stored object itself or on its referent.
            for candidate in (receiver, receiver() if callable(receiver) else None):
                if candidate is not None and \
                        getattr(candidate, "_pcse_handler", None) is handler:
                    try:
                        sig.disconnect(receiver, sender=self.kiosk)
                    except Exception:
                        sig.disconnect(candidate, sender=self.kiosk)
                    break
