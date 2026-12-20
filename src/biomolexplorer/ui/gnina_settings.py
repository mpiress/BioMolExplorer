"""Engine, availability and ranking metric for the two GNINA blocks.

Three things this panel exists to say on screen, rather than leave to be
discovered when a run fails:

* **Which engine would run, and whether there is one.** GNINA is optional, so
  an absent engine is a state the form reports and not an error that blocks
  it: the block can be configured and saved on a host that has no GNINA. The
  binary itself is the administrator's, as DOCK6's is, so the field shows it
  and does not offer to change it.
* **That the three metrics are one engine's.** CNNscore, CNNaffinity and
  minimizedAffinity come from the same model evaluated once. The screen says
  so where the metric is chosen, because the consensus averages its sources
  and a reader who picks two of them is not adding a second opinion.
* **That a campaign without the network has no CNN metric to rank by.** The
  contract already refuses that combination; here it is named beside the
  fields that produce it, while there is still something to change.
"""
import flet as ft
from biomolexplorer.gnina_docking_config import ranks_by_absent_network
from .settings_layout import section

CORRELATION = ('CNNscore, CNNaffinity e minimizedAffinity vêm da mesma rede, avaliada uma única vez. '
               'No consenso elas não são evidências independentes: use uma métrica por fonte.')
WITHOUT_NETWORK = ('Sem a rede convolucional não há CNNscore nem CNNaffinity nesta tabela. '
                   'Ranqueie por minimizedAffinity ou escolha outra estratégia.')
ABSENT = ('GNINA indisponível neste servidor. O bloco pode ser configurado e salvo; '
          'a execução depende de o administrador instalar o motor.')
UNAVAILABLE_COLOR = '#B45309'
AVAILABLE_COLOR = '#15803D'
NOTE_COLOR = '#475569'

# The keys this panel takes over from the generic field list, per operation.
ENGINE = ('gnina_path',)
RANKING = ('ranking_metric', 'cnn_scoring', 'cnn_model', 'scoring')
RESOURCES = ('use_gpu', 'gpu_device', 'cpu_count', 'seed', 'timeout')


class GninaSettings:
    """Re-home the engine's own fields; the generic form keeps everything else."""

    def __init__(self, form):
        self.form = form; self.ui = form.ui
        service = getattr(self.ui, 'service', None)
        self.executable = getattr(service, 'gnina_path', None)
        self.version = getattr(service, 'gnina_version', None) or ''
        self.readiness = ft.Text(self.availability(), size=12,
            color=AVAILABLE_COLOR if self.executable and self.version else UNAVAILABLE_COLOR)
        self.correlation = ft.Text(CORRELATION, size=12, color=NOTE_COLOR)
        self.without_network = ft.Text(WITHOUT_NETWORK, size=12, color=UNAVAILABLE_COLOR, visible=False)
        groups = [('Motor', 'O executável é o da instalação deste servidor; a etapa registra a versão em cada resultado.',
                   self.claim(ENGINE)+[self.readiness]),
                  ('Ranqueamento', 'A métrica escolhida ordena a tabela publicada e é a que o consenso lê.',
                   self.claim(RANKING)+[self.correlation, self.without_network]),
                  ('Recursos computacionais', 'A GPU é opcional nos dois sentidos: sem ela a etapa roda em CPU.',
                   self.claim(RESOURCES))]
        self.control = ft.Container(data='wide', content=ft.Column(
            [section(title, controls, description) for title, description, controls in groups if controls],
            spacing=18))
        strategy = form.field_controls.get('cnn_scoring')
        if strategy is not None:
            strategy.on_select = self.strategy_changed
        metric = form.field_controls.get('ranking_metric')
        if metric is not None:
            metric.on_select = self.strategy_changed
        self.sync()

    def claim(self, keys):
        """Take these controls out of the generic field list and into a section."""
        taken = []
        for key in keys:
            control = self.form.field_controls.get(key)
            if control is None:
                continue
            if control in self.form.controls:
                self.form.controls.remove(control)
            taken.append(control)
        return taken

    def availability(self):
        if self.executable is None:
            return ABSENT
        if not self.version:
            return ('GNINA em '+str(self.executable)+' não informa a versão: os resultados não seriam reproduzíveis.')
        return 'GNINA '+self.version+' disponível em '+str(self.executable)+'.'

    def strategy_changed(self, e=None):
        self.sync()
        if e is not None:
            self.ui.page.update()

    def sync(self):
        """A CNN metric without the network is the one combination to call out."""
        self.without_network.visible = ranks_by_absent_network(
            getattr(self.form.field_controls.get('cnn_scoring'), 'value', None),
            getattr(self.form.field_controls.get('ranking_metric'), 'value', None))
