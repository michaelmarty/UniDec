"""wx controls backed by parameter metadata."""

from math import isfinite

import wx

from unidec.modules.unidec_parameters import SCALAR_PARAMETER_SPECS


_PARAMETER_SPECS = {spec.attribute: spec for spec in SCALAR_PARAMETER_SPECS}


def add_numeric_control(controls, parent, attribute, size, **kwargs):
    control = NumericParameterCtrl(parent, attribute, size, **kwargs)
    controls.append(control)
    return control


def save_parameter_controls(*groups, defaults=None):
    """Validate numeric fields before applying any control values."""
    numeric_values = []
    other_controls = []
    for config, controls in groups:
        for control in controls:
            if isinstance(control, NumericParameterCtrl):
                value, reset = control.read(defaults)
                numeric_values.append((config, control, value, reset))
            else:
                other_controls.append((config, control))
    for config, control, value, reset in numeric_values:
        setattr(config, control.spec.attribute, value)
        if reset:
            control.load(config)
    for config, control in other_controls:
        control.save(config)


def apply_adduct_polarity(config, mass_control, negative):
    mass = config.adductmass
    wrong_sign = mass > 0 if negative else mass < 0
    if wrong_sign:
        config.adductmass = -mass
        mass_control.SetValue(str(config.adductmass))


def set_parameter_tooltip(control, attribute):
    spec = _PARAMETER_SPECS[attribute]
    control.SetToolTip(spec.tooltip or spec.description)


def _add_control(controls, control, attribute, *, show_tooltip=True):
    control.spec = _PARAMETER_SPECS[attribute] if isinstance(attribute, str) else attribute
    if show_tooltip:
        tooltip = control.spec.tooltip or control.spec.description
        if tooltip:
            control.SetToolTip(tooltip)
    controls.append(control)
    return control


def add_checkbox_control(controls, parent, attribute, label, *, load_type=bool, save_type=int):
    control = ParameterCheckBox(parent, label=label)
    control.load_type = load_type
    control.save_type = save_type
    return _add_control(controls, control, attribute)


def add_choice_control(controls, parent, attribute, label, *,
                       choice_limit=None, fallback=None, show_tooltip=True, selection_type=int, **kwargs):
    labels = _PARAMETER_SPECS[attribute].choice_labels[:choice_limit]
    control = ParameterRadioBox(parent, label=label, choices=labels, **kwargs)
    control.fallback = fallback
    control.selection_type = selection_type
    return _add_control(controls, control, attribute, show_tooltip=show_tooltip)


def add_dropdown_control(controls, parent, attribute, size=wx.DefaultSize, *,
                         choices=None, show_tooltip=True, selection_type=int):
    if choices is None:
        choices = _PARAMETER_SPECS[attribute].choice_labels
    control = ParameterChoice(parent, choices=choices, size=size)
    control.selection_type = selection_type
    return _add_control(controls, control, attribute, show_tooltip=show_tooltip)


def add_colormap_controls(controls, cmap, peakcmap, spectracmap=None):
    fields = [(cmap, "cmap", "cmaps2"), (peakcmap, "peakcmap", "cmaps")]
    if spectracmap is not None:
        fields.append((spectracmap, "spectracmap", "cmaps"))
    controls.append(ColormapControls(fields))


class ParameterCheckBox(wx.CheckBox):
    def load(self, config):
        self.SetValue(self.load_type(getattr(config, self.spec.attribute)))

    def save(self, config):
        setattr(config, self.spec.attribute, self.save_type(self.GetValue()))


class ParameterRadioBox(wx.RadioBox):
    def load(self, config):
        try:
            selection = self.selection_type(getattr(config, self.spec.attribute))
            # Check the range here: wx only raises for a bad index in some builds (not macOS).
            if not 0 <= selection < self.GetCount():
                raise ValueError(f"{self.spec.attribute} selection {selection} is out of range")
            self.SetSelection(selection)
        except (TypeError, ValueError, OverflowError, wx.PyAssertionError):
            if self.fallback is None:
                raise
            self.SetSelection(self.fallback)

    def save(self, config):
        setattr(config, self.spec.attribute, self.GetSelection())


class ParameterChoice(wx.Choice):
    def load(self, config):
        self.SetSelection(self.selection_type(getattr(config, self.spec.attribute)))

    def save(self, config):
        setattr(config, self.spec.attribute, self.GetSelection())


class ColormapControls:
    def __init__(self, fields):
        self.fields = fields
        for control, attribute, _ in self.fields:
            set_parameter_tooltip(control, attribute)

    def load(self, config):
        try:
            for control, attribute, choices in self.fields:
                control.SetSelection(getattr(config, choices).index(getattr(config, attribute)))
        except ValueError:
            import matplotlib

            message = "Could not find the specified color map. Try upgrading to the latest version of matplotlib."
            if len(self.fields) == 3:
                print(message, config.cmap, config.peakcmap)
            else:
                print(message)
            print("Current version:", matplotlib.__version__)
            for control, attribute, _ in self.fields:
                control.SetSelection(config.cmaps.index(_PARAMETER_SPECS[attribute].default))

    def save(self, config):
        for control, attribute, _ in self.fields:
            setattr(config, attribute, str(control.GetStringSelection()))


class NumericParameterCtrl(wx.TextCtrl):
    def __init__(self, parent, attribute, size, *, tooltip=None, display_type=str, parser=None):
        super().__init__(parent, value="", size=size)
        self.spec = _PARAMETER_SPECS[attribute] if isinstance(attribute, str) else attribute
        self.display_type = display_type
        self.parser = parser if parser is not None else self.spec.dtype
        if tooltip is None:
            tooltip = self.spec.tooltip or self.spec.description
        if tooltip:
            self.SetToolTip(tooltip)

    def load(self, config):
        value = getattr(config, self.spec.attribute)
        self.SetValue("" if self.spec.optional and value in (None, "") else str(self.display_type(value)))

    def save(self, config):
        save_parameter_controls((config, (self,)))

    def read(self, defaults=None):
        raw_text = self.GetValue()
        text = raw_text.strip()
        if self.spec.optional and text.lower() in ("", "auto", "none"):
            return None, not text and bool(raw_text)
        if not text:
            default = self.spec.default if defaults is None else defaults.get(self.spec.attribute, self.spec.default)
            return self.parser(default), True
        try:
            value = self.parser(text)
            if self.parser is not int and not isfinite(value):
                raise ValueError
        except (ValueError, TypeError, OverflowError):
            expected = "an integer" if self.parser is int else "a finite number"
            message = f"Enter {expected} for {self.spec.attribute}. Received {text!r}."
            wx.MessageBox(message, "Invalid parameter", wx.OK | wx.ICON_ERROR, self)
            self.SetFocus()
            self.SelectAll()
            raise ValueError(message) from None
        return value, False
