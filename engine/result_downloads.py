"""Serialize the same typed result table as CSV, TSV, or Excel."""
import csv
import io
from pathlib import Path

from openpyxl import Workbook, load_workbook
from openpyxl.styles import Alignment, Font, PatternFill
from openpyxl.utils import get_column_letter

FORMATS = {
    'csv': 'text/csv',
    'tsv': 'text/tab-separated-values',
    'xlsx': 'application/vnd.openxmlformats-officedocument.spreadsheetml.sheet',
}

PRIORITIZATION_TEMPLATE = Path(__file__).resolve().parents[1] / '1.data/export_templates/kinase_prioritization_template.xlsx'


def serialize_kinase_activity(activity, source=None):
    """Two aligned matrices; preserve numeric activity and literal identifiers."""
    activity = activity.dropna(how='all')
    source = source.reindex(index=activity.index, columns=activity.columns) if source is not None else activity.where(activity.isna())
    workbook = Workbook()
    for index, (name, frame) in enumerate([('Kinase activity', activity), ('Activity source', source)]):
        sheet = workbook.active if index == 0 else workbook.create_sheet()
        sheet.title = name
        sheet.append(['UniProtID', *frame.columns])
        values = frame.astype(object).where(frame.notna(), None)
        for kinase, row in zip(frame.index, values.itertuples(index=False, name=None)):
            sheet.append([str(kinase), *row])
        for row in sheet:
            for cell in row:
                if isinstance(cell.value, str):
                    cell.data_type = 's'
                cell.font = Font(name='DengXian', size=12)
        for column, label in enumerate(['UniProtID', *frame.columns], start=1):
            sheet.column_dimensions[get_column_letter(column)].width = max(16, min(40, len(str(label)) + 3))
    data = io.BytesIO()
    workbook.save(data)
    workbook.close()
    data.seek(0)
    return data


def serialize_prioritization(rows, input_type=None):
    """Preserve template styles and match activity labels to the input provenance."""
    workbook = load_workbook(PRIORITIZATION_TEMPLATE)
    sheet = workbook['Kinase prioritization']
    phosphorylation = (input_type == 'phosphorylation' if input_type is not None
                       else bool(rows and 'Activity Z' in rows[0]))
    label = 'Activity Z' if phosphorylation else 'Activity'
    if rows:
        for column, value in enumerate(rows[0], start=1):
            sheet.cell(1, column, value)
    sheet['A1'] = 'Sample ID'
    sheet['H1'] = label
    readme = workbook['README']
    readme['B6'] = (
        'Activity-based candidate selection category. high: Activity Z > 1.282; '
        'positive: Activity Z > 0 if no kinase exceeds 1.282. '
        'Up to 10 candidates are selected, retaining ties at the cutoff.'
        if phosphorylation else
        'Activity-based candidate selection category. positive: Activity > 0. '
        'Up to 10 candidates are selected, retaining ties at the cutoff.'
    )
    readme['A12'] = label
    readme['B12'] = ('Standardized kinase activity inferred from phosphorylation data.'
                     if phosphorylation else
                     'Uploaded kinase activity, preserved on its supplied scale.')
    for row in rows[1:]:
        sheet.append(row)
    for row in sheet.iter_rows(min_row=2):
        for cell in row:
            if isinstance(cell.value, str):
                cell.data_type = 's'
            cell.font = Font(name='DengXian', size=12)
    data = io.BytesIO()
    workbook.save(data)
    workbook.close()
    data.seek(0)
    return data


def serialize_result_table(rows, file_format, sheet_name):
    if file_format not in FORMATS:
        raise ValueError('Unsupported result format')
    if file_format != 'xlsx':
        text = io.StringIO(newline='')
        csv.writer(text, delimiter='\t' if file_format == 'tsv' else ',').writerows(rows)
        return io.BytesIO(text.getvalue().encode('utf-8'))

    workbook = Workbook()
    sheet = workbook.active
    sheet.title = sheet_name
    for row in rows:
        sheet.append(row)
    # Sample identifiers and path strings remain literal text in Excel.
    for row in sheet:
        for cell in row:
            if isinstance(cell.value, str):
                cell.data_type = 's'
    for cell in sheet[1]:
        cell.font = Font(bold=True, color='FFFFFF')
        cell.fill = PatternFill('solid', fgColor='17679E')
        cell.alignment = Alignment(wrap_text=True, vertical='center')
    sheet.row_dimensions[1].height = 32
    sheet.freeze_panes = 'A2'
    sheet.auto_filter.ref = sheet.dimensions
    for index in range(1, sheet.max_column + 1):
        longest = max((len(str(cell.value)) for column in sheet.iter_cols(min_col=index, max_col=index)
                       for cell in column if cell.value is not None), default=10)
        sheet.column_dimensions[get_column_letter(index)].width = min(65, max(14, longest + 2))
    data = io.BytesIO()
    workbook.save(data)
    workbook.close()
    data.seek(0)
    return data
