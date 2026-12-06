# Registros de decisões de arquitetura

Os ADRs (Architecture Decision Records) documentam as decisões da arquitetura de
artefatos científicos descrita em #6 e nas sub-issues PHASE-00 a PHASE-08
(#7 a #15). Cada decisão registra contexto, alternativas, solução, justificativa,
compromissos, implicações científicas e de migração, requisitos de validação e
desvios da especificação de referência.

## Processo

- Um ADR é criado na fase indicada abaixo, com status **Proposta**, a partir do
  [modelo](adr/0000-template.md).
- A decisão passa a **Aceita** quando os critérios AC associados têm evidência
  verificável. Uma decisão substituída nunca é apagada: recebe o status
  **Substituída por ADR-XXX**.
- Os números são permanentes e não são reutilizados.
- Cada ADR tem uma versão em português (`docs/adr/`) e uma em inglês
  (`docs/en/adr/`).

## Índice

| ADR | Decisão | Fase | Status |
| --- | --- | --- | --- |
| ADR-001 | [Modelo de identidade dos artefatos científicos](adr/0001-artifact-identity-model.md) | PHASE-01 | Aceita |
| ADR-002 | [Tecnologia do catálogo persistente de metadados](adr/0002-catalog-technology.md) | PHASE-01 | Aceita |
| ADR-003 | [Estratégia de armazenamento endereçado por conteúdo](adr/0003-content-addressable-storage.md) | PHASE-02 | Aceita |
| ADR-004 | [Modelo de assinatura do cache computacional](adr/0004-cache-signature-model.md) | PHASE-03 | Aceita |
| ADR-005 | [Rastreamento de dependências e invalidação](adr/0005-dependency-invalidation.md) | PHASE-04 | Aceita |
| ADR-006 | [Armazenamento de conjuntos de dados analíticos](adr/0006-analytical-dataset-storage.md) | PHASE-05 | Aceita |
| ADR-007 | [Interfaces unificadas de acesso a dados](adr/0007-unified-data-access.md) | PHASE-05 | Aceita |
| ADR-008 | [Publicação transacional e recuperação](adr/0008-transactional-publication.md) | PHASE-02 | Aceita |
| ADR-009 | [Migração de projetos e compatibilidade retroativa](adr/0009-project-migration-and-compatibility.md) | PHASE-07 | Aceita |
| ADR-010 | [Ciclo de vida e retenção de artefatos](adr/0010-artifact-lifecycle-and-retention.md) | PHASE-07 | Aceita |
| ADR-011 | [Recuperação de dados para visualização](adr/0011-visualization-data-retrieval.md) | PHASE-06 | Aceita |
| ADR-012 | [Autoridade dos metadados científicos e proveniência](adr/0012-metadata-authority-and-provenance.md) | PHASE-07 | Aceita |
| ADR-013 | [Resultados publicados sob gestão do armazenamento por conteúdo](adr/0013-published-result-management.md) | Seguimento (#52) | Aceita |

## Evidência de partida

A avaliação da PHASE-00 está em
[docs/validation/artifact_architecture_assessment_2026-11-26](validation/artifact_architecture_assessment_2026-11-26/README.md).
Ela contém o inventário, as medições de referência, o registro de requisitos e o
plano de implementação que cada ADR deve considerar.
