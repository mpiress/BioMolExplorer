"""Which engines the consensus reads, and what each one contributes.

The model behind this block takes any number of ranking sources. The canvas
offers one port per engine the platform has, and this panel is where the
campaign says what to do with however many are connected:

* **Which sources are in.** Named on screen, from the connections, so that a
  consensus of two engines on a canvas that offers three is a visible choice
  and not an oversight.
* **How much coverage a compound needs.** With two engines, requiring both and
  requiring at least two are the same rule. At three they stop being the same,
  and the one in force is the one the campaign picked.
* **Which metric GNINA contributes, and that its three are one engine's.** The
  metric is the one the GNINA block ranked by, read from the table it wrote
  rather than asked a second time here, because a second answer could disagree
  with the numbers in the column. The screen says the three metrics come from
  one model, so that a reader who wanted a second opinion knows this is not
  where one comes from.
"""
import flet as ft
from biomolexplorer.gnina_engine import CORRELATED
from .settings_layout import section

ENGINE_PORTS = (('base_vina_path', 'vina', 'AutoDock Vina'),
                ('base_dock6_path', 'dock6', 'DOCK6'),
                ('base_gnina_path', 'gnina', 'GNINA'))
CORRELATION = ('As métricas do GNINA (' + ', '.join(CORRELATED) + ') vêm da mesma rede, avaliada uma vez: '
               'no consenso elas contam como um motor, não como várias evidências. O consenso lê a métrica '
               'que o bloco do GNINA usou para ranquear, declarada na própria tabela.')
SINGLE = ('Com um único motor conectado não há consenso a calcular. Conecte ao menos dois resultados '
          'de docking.')
NOTE_COLOR = '#475569'
WARN_COLOR = '#B45309'
DEFAULT_POSE = ''


class ConsensusSettings:
    """Coverage policy and pose precedence, named after the connected engines."""

    def __init__(self, form):
        self.form = form; self.ui = form.ui; self.writable = form.writable
        self.stage = form.stage
        self.sources = ft.Text(size=12, color=NOTE_COLOR)
        self.correlation = ft.Text(CORRELATION, size=12, color=NOTE_COLOR, visible=False)
        self.warning = ft.Text(SINGLE, size=12, color=WARN_COLOR, visible=False)
        self.pose_order = ft.Dropdown(label='Motor cuja pose representa a linha',
            value=self.saved_pose_order(), disabled=not self.writable,
            options=[ft.DropdownOption(key=DEFAULT_POSE, text='Precedência padrão da campanha')])
        # The generic field loop already made a text field for each of these;
        # the panel replaces them with controls that name their own choices.
        for key in ('pairing', 'pose_order'):
            generic = form.field_controls.get(key)
            if generic is not None and generic in form.controls:
                form.controls.remove(generic)
        pairing = form.field_controls.get('pairing')
        controls = [c for c in (pairing, self.pose_order) if c is not None]
        self.control = ft.Container(data='wide', content=section(
            'Consenso', controls+[self.sources, self.correlation, self.warning],
            'Um motor por porta; o consenso combina os que estiverem conectados.'))
        form.field_controls['pose_order'] = self.pose_order
        form.readers['pose_order'] = self.read
        for field, name, label in ENGINE_PORTS:
            editor = form.input_editors.get(field)
            if editor is not None:
                editor.on_change = self.sync
        self.sync()

    def saved_pose_order(self):
        saved = self.stage['parameters'].get('pose_order') or []
        return str(saved[0]) if saved else DEFAULT_POSE

    def connected(self):
        """The engines this block actually reads, in the order the model declares."""
        names = []
        for field, name, label in ENGINE_PORTS:
            editor = self.form.input_editors.get(field)
            bound = bool(self.stage.get('bindings', {}).get(field)) or bool(
                self.stage['parameters'].get(field))
            if editor is not None:
                bound = bound or any(source.value for source, selector, _ in editor.rows)
            if bound:
                names.append((name, label))
        return names

    def read(self):
        """A declared precedence, or nothing and let the model use its own.

        Naming one engine is naming the first of the precedence, not the whole
        of it: `consensus_model.pose_names` completes the list with the sources
        the campaign did not rank, so a row never loses its pose because the
        chosen engine had none for that compound.
        """
        chosen = self.pose_order.value or DEFAULT_POSE
        return [chosen] if chosen else None

    def sync(self, e=None):
        connected = self.connected()
        names = [name for name, label in connected]
        self.sources.value = ('Motores conectados: '+' · '.join(label for name, label in connected)
                             if connected else 'Nenhum motor conectado ainda.')
        self.correlation.visible = 'gnina' in names
        self.warning.visible = len(connected) == 1
        options = [ft.DropdownOption(key=DEFAULT_POSE, text='Precedência padrão da campanha')]
        options += [ft.DropdownOption(key=name, text=label) for name, label in connected]
        self.pose_order.options = options
        if self.pose_order.value not in {option.key for option in options}:
            self.pose_order.value = DEFAULT_POSE
        if e is not None:
            self.ui.page.update()
