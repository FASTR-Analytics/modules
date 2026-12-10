import type {
  MetricDefinitionGithub,
  VizPreset,
} from "../../.validation/_module_definition_github.ts";

export const vizPresets: VizPreset[] = [];

export const metric: MetricDefinitionGithub = {
  id: "m6-04-03",
  resultsObjectId: "M6_zero_dose_admin2.csv",
  valueProps: ["zero_dose_share_survey", "zero_dose_share_hmis"],
  valueFunc: "AVG",
  valueLabelReplacements: {
    zero_dose_share_survey: {
        en: "Survey-anchored estimate",
        fr: "Estimation ancrée sur l'enquête",
        pt: "Estimativa ancorada no inquérito",
      },
    zero_dose_share_hmis: {
        en: "Estimate from HMIS coverage",
        fr: "Estimation à partir de la couverture SNIS",
        pt: "Estimativa a partir da cobertura do SIS",
      },
  },
  label: {
      en: "Zero-dose children (share)",
      fr: "Enfants zéro dose (proportion)",
      pt: "Crianças com dose zero (proporção)",
    },
  variantLabel: {
      en: "Admin area 2",
      fr: "Zone administrative 2",
      pt: "Área administrativa 2",
    },
  requiredDisaggregationOptions: [
    "admin_area_2",
    "year",
  ],
  formatAs: "percent",
  aiDescription: {
    summary: {
      en:
        "Share of target infants who did not receive a first dose of Penta (DTP1).",
      fr:
        "Proportion des nourrissons cibles n'ayant pas reçu de première dose de Penta (DTP1).",
      pt:
        "Proporção de lactentes-alvo que não receberam a primeira dose de Penta (DTP1).",
    },
    methodology: {
      en:
        "Survey-anchored: share = 1 - survey Penta1 coverage (survey value, or m006 projection between surveys); number = Penta1 doses / survey coverage - Penta1 doses (Countdown 2030 approach, independent of the population denominator). From HMIS coverage: share = 1 - HMIS Penta1 coverage with the selected denominator; number = target infants - Penta1 doses.",
      fr:
        "Ancrée sur l'enquête : proportion = 1 - couverture Penta1 de l'enquête (valeur d'enquête, ou projection m006 entre enquêtes) ; nombre = doses Penta1 / couverture de l'enquête - doses Penta1 (approche Countdown 2030, indépendante du dénominateur de population). À partir de la couverture SNIS : proportion = 1 - couverture Penta1 SNIS avec le dénominateur sélectionné ; nombre = nourrissons cibles - doses Penta1.",
      pt:
        "Ancorada no inquérito: proporção = 1 - cobertura Penta1 do inquérito (valor do inquérito, ou projeção m006 entre inquéritos); número = doses Penta1 / cobertura do inquérito - doses Penta1 (abordagem Countdown 2030, independente do denominador populacional). A partir da cobertura do SIS: proporção = 1 - cobertura Penta1 do SIS com o denominador selecionado; número = lactentes-alvo - doses Penta1.",
    },
    interpretation: {
      en:
        "Higher values mean more children missed by the immunization programme; lower is better. The two estimates should be close where the denominator is reliable.",
      fr:
        "Des valeurs plus élevées signifient davantage d'enfants non atteints par le programme de vaccination ; une valeur plus basse est meilleure. Les deux estimations devraient être proches lorsque le dénominateur est fiable.",
      pt:
        "Valores mais elevados significam mais crianças não alcançadas pelo programa de vacinação; quanto mais baixo, melhor. As duas estimativas devem ser próximas quando o denominador é fiável.",
    },
    typicalRange: {
      en:
        "0-30% in most countries.",
      fr:
        "0-30 % dans la plupart des pays.",
      pt:
        "0-30% na maioria dos países.",
    },
    disaggregationGuidance: {
      en:
        "Disaggregate by admin_area_2 and year. Read the survey-anchored and HMIS estimates side by side.",
      fr:
        "Désagréger par admin_area_2 et year. Lire côte à côte les estimations ancrées sur l'enquête et celles du SNIS.",
      pt:
        "Desagregar por admin_area_2 e year. Ler lado a lado as estimativas ancoradas no inquérito e as do SIS.",
    },
    caveats: {
      en:
        "The HMIS estimate is left blank where HMIS coverage exceeds 100% (denominator too small) or where the denominator is derived from Penta1 itself. The survey-anchored estimate needs a survey value for the area; between surveys it follows the HMIS trend. Counts for the current year cover only the months reported so far.",
      fr:
        "L'estimation SNIS est laissée vide lorsque la couverture SNIS dépasse 100 % (dénominateur trop petit) ou lorsque le dénominateur est dérivé du Penta1 lui-même. L'estimation ancrée sur l'enquête nécessite une valeur d'enquête pour la zone ; entre deux enquêtes, elle suit la tendance du SNIS. Les nombres de l'année en cours ne couvrent que les mois déjà rapportés.",
      pt:
        "A estimativa do SIS fica em branco quando a cobertura do SIS excede 100% (denominador demasiado pequeno) ou quando o denominador é derivado do próprio Penta1. A estimativa ancorada no inquérito requer um valor de inquérito para a área; entre inquéritos, segue a tendência do SIS. Os números do ano corrente cobrem apenas os meses já reportados.",
    },
  },
  postAggregationExpression: null,
  importantNotes: null,
  hide: false,
  catalogExpressionEvaluation: null,
  vizPresets,
};
